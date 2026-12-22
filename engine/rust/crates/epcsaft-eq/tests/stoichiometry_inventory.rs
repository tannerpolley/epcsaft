//! Analytic reaction networks and inventory witnesses for #621. The smooth
//! acceptance tolerance is the Stage 3 gate, in mol or dimensionless units.
use epcsaft_eq::inventory::*;
use epcsaft_eq::math::{LuControls, Matrix, SimplexControls, SimplexStatus};
use epcsaft_eq::stoichiometry::*;

const T: f64 = 1e-12;
const LU: LuControls = LuControls {
    pivot_tolerance: 1e-14,
    residual_tolerance: T,
};
const CHEM: StoichiometryControls = StoichiometryControls {
    lu: LU,
    charge_tolerance: T,
    zero_tolerance: 1e-14,
};
const LP: SimplexControls = SimplexControls {
    lu: LU,
    feasibility_tolerance: T,
    optimality_tolerance: T,
    ray_tolerance: T,
    row_scale_cap: 1e12,
    max_iterations: 100,
};

fn matrix<const M: usize, const N: usize>(data: [[f64; N]; M]) -> Matrix {
    Matrix::from_fn(M, N, |i, j| data[i][j])
}

fn close(x: f64, expected: f64) {
    assert!((x - expected).abs() <= T, "{x} vs {expected}");
}

fn same(x: &[f64], expected: &[f64]) {
    assert_eq!(x.len(), expected.len());
    for (&a, &b) in x.iter().zip(expected) {
        close(a, b);
    }
}

#[test]
fn water_dissociation_conserves_atoms_and_charge_but_changes_mole_count() {
    let system = Stoichiometry::new(&matrix([[-1., 1., 1.]]), &[0, 1, -1], CHEM).unwrap();
    // Native carrier order, first water then the positive ion.
    assert_eq!(*system.balances(), matrix([[1., 0., 1.], [0., 1., -1.]]));
    system
        .verify_groups(&matrix([[2., 1., 1.], [1., 0., 1.]]))
        .unwrap();
    assert_eq!(
        system.verify_groups(&matrix([[1., 1., 1.]])),
        Err(StoichiometryError::BalanceViolation(0))
    );
    let feed = [1., 0., 0.];
    same(
        &system.amounts(&feed, &[0.125]).unwrap(),
        &[0.875, 0.125, 0.125],
    );
    assert_eq!(system.redundant_charge_row(&feed).unwrap(), Some(1));
    assert_eq!(
        system.amounts(&feed, &[1.1]),
        Err(StoichiometryError::NegativeAmount(0))
    );
    assert_eq!(
        system.verify_conservation(&feed, &[0.8, 0.1, 0.1]),
        Err(StoichiometryError::BalanceViolation(0))
    );
    assert!(matches!(
        Stoichiometry::new(&matrix([[-1., 1., 1.]]), &[0, 1, -2], CHEM),
        Err(StoichiometryError::ChargedReaction(0))
    ));
}

#[test]
fn carbamate_and_bicarbonate_network_eliminates_dependent_hydrolysis() {
    // H2O, CO2, MEA, MEAH+, HCO3-, MEACOO-, H+, OH-.
    let nu = matrix([
        [-1., 0., 0., 0., 0., 0., 1., 1.],
        [0., 0., -1., 1., 0., 0., -1., 0.],
        [-1., -1., 0., 0., 1., 0., 1., 0.],
        [0., -1., -2., 1., 0., 1., 0., 0.],
        [-1., 0., 1., 0., 1., -1., 0., 0.],
    ]);
    let s = Stoichiometry::new(&nu, &[0, 0, 0, 1, -1, -1, 1, -1], CHEM).unwrap();
    assert_eq!((s.independent().rows(), s.balances().rows()), (4, 4));
    for i in 0..5 {
        for j in 0..8 {
            close(
                (0..4)
                    .map(|k| s.expansion()[(i, k)] * s.independent()[(k, j)])
                    .sum(),
                nu[(i, j)],
            );
        }
    }
    s.verify_groups(&matrix([
        [0., 1., 2., 2., 1., 3., 0., 0.], // carbon
        [0., 0., 1., 1., 0., 1., 0., 0.], // amine nitrogen
        [1., 2., 1., 1., 3., 3., 0., 1.], // oxygen
        [2., 0., 7., 8., 1., 6., 1., 1.], // hydrogen
    ]))
    .unwrap();
    let feed = [50., 2., 5., 0., 0., 0., 0., 0.];
    let state = s.amounts(&feed, &[0., 0.5, 0.5, 1., 0.25]).unwrap();
    same(&state, &[49.25, 0.5, 2.75, 1.5, 0.75, 0.75, 0., 0.]);
    same(
        &s.amounts(&feed, &[0., 0.75, 0.75, 0.75, 0.]).unwrap(),
        &state,
    );
}

#[test]
fn nonreacting_chloride_brine_keeps_individual_ion_inventories() {
    let s = Stoichiometry::new(&Matrix::new(0, 4, vec![]).unwrap(), &[0, 1, 1, -1], CHEM).unwrap();
    let feed = [55., 0.75, 0.25, 1.];
    assert_eq!(s.feed_balances(&feed).unwrap(), feed);
    assert_eq!(
        s.feed_balances(&[55., 0.75, 0.25, 0.9]),
        Err(StoichiometryError::ChargedFeed)
    );
    assert_eq!(
        s.verify_conservation(&feed, &[55., 0.25, 0.75, 1.]),
        Err(StoichiometryError::BalanceViolation(1))
    );
    let exact = Stoichiometry::new(
        &Matrix::new(0, 3, vec![]).unwrap(),
        &[1, 1, -1],
        StoichiometryControls {
            charge_tolerance: 0.,
            ..CHEM
        },
    )
    .unwrap();
    assert_eq!(
        exact.feed_balances(&[1., 1e-25, 1.]),
        Err(StoichiometryError::ChargedFeed)
    );
}

#[test]
fn assemblage_ties_trace_and_close_but_distinct_costs() {
    let cols = matrix([[1., 0., 1., 1.], [0., 1., 1., 1.]]);
    let tied = frozen_assemblage(&[7., 7.], &cols, &[-1., -1.], LP).unwrap();
    same(&tied.amounts_mol, &[0., 0., 7., 0.]);
    close(tied.certificate.y.iter().sum(), -1.);
    let distinct =
        frozen_assemblage(&[1.], &matrix([[1., 1., 1.]]), &[-1., -1. - 1e-11], LP).unwrap();
    same(&distinct.amounts_mol, &[0., 0., 1.]);
    let trace = 5e-10;
    let tiny = frozen_assemblage(
        &[0.5, 0.5],
        &matrix([[1., 0., 1. - trace], [0., 1., trace]]),
        &[-1.],
        LP,
    )
    .unwrap();
    let entering = 0.5 / (1. - trace);
    same(&tiny.amounts_mol, &[0., 0.5 - trace * entering, entering]);
    // The first entrant consumes two units. Maximizing its amount on the
    // zero-cost face must still give priority to the present column.
    let present = frozen_assemblage(&[4.], &matrix([[1., 2.]]), &[0.], LP).unwrap();
    same(&present.amounts_mol, &[4., 0.]);
}

#[test]
fn assemblage_refusals_retain_farkas_and_recession_certificates() {
    assert!(matches!(
        frozen_assemblage(&[1.], &matrix([[1., 1., 1.]]), &[-1.], LP),
        Err(InventoryError::DependentPresent)
    ));
    let Err(InventoryError::Infeasible(r)) =
        frozen_assemblage(&[-1.], &matrix([[1., 1.]]), &[-1.], LP)
    else {
        panic!()
    };
    let SimplexStatus::Infeasible { dual_ray } = r.status else {
        panic!()
    };
    assert!(dual_ray[0] < 0.);
    let Err(InventoryError::Unbounded(r)) =
        frozen_assemblage(&[1.], &matrix([[1., -1.]]), &[-1.], LP)
    else {
        panic!()
    };
    let SimplexStatus::Unbounded { primal_ray } = r.status else {
        panic!()
    };
    close(r.x[0] - r.x[1], 1.);
    close(primal_ray[0], primal_ray[1]);
    assert!(primal_ray[1] > 0.);
    assert!(matches!(
        frozen_assemblage(
            &[1.],
            &matrix([[1., 1.]]),
            &[-1.],
            SimplexControls {
                max_iterations: 0,
                ..LP
            }
        ),
        Err(InventoryError::ExhaustedWork(_))
    ));
}

#[test]
fn simultaneous_brine_donors_are_individually_neutral_and_supply_limited() {
    // NaCl and LiCl donors. Each supplies 1 mol of salt per 4 mol trial.
    let donors = Donors {
        balances: &Matrix::identity(3),
        charges: &[1, 1, -1],
        available_mol: &matrix([[1., 0., 1.], [0., 2., 2.]]),
        feed_total_mol: 6.,
    };
    let trial = [0.25, 0.25, 0.5];
    let transfer = donor_transfer(donors, &trial, 0., LP).unwrap();
    close(transfer.capacity_mol, 4.);
    same(&transfer.per_mole[0], &[0.25, 0., 0.25]);
    same(&transfer.per_mole[1], &[0., 0.25, 0.25]);
    close(*transfer.certificate.x.last().unwrap(), 4. / 6.);
    let Err(InventoryError::Infeasible(r)) = donor_transfer(donors, &trial, 5., LP) else {
        panic!()
    };
    assert!(matches!(r.status, SimplexStatus::Infeasible { .. }));
    assert!(matches!(
        donor_transfer(donors, &[0.5, 0.25, 0.25], 0., LP),
        Err(InventoryError::InvalidInput)
    ));
}

#[test]
fn isolated_neutral_trace_is_split_proportionally_without_matrix_cutoff() {
    let donors = Donors {
        balances: &Matrix::identity(3),
        charges: &[0, 1, -1],
        available_mol: &matrix([[1e-300, 1., 1.], [3e-300, 2., 2.]]),
        feed_total_mol: 6.,
    };
    let trial = [1e-300, 0.5, 0.5];
    let t = donor_transfer(donors, &trial, 0., LP).unwrap();
    close(t.capacity_mol, 4.);
    close(t.per_mole[0][0] / 1e-300, 0.25);
    close(t.per_mole[1][0] / 1e-300, 0.75);
    let empty = Donors {
        available_mol: &matrix([[0., 1., 1.]]),
        ..donors
    };
    close(
        donor_transfer(empty, &trial, 0., LP).unwrap().capacity_mol,
        0.,
    );
    assert!(matches!(
        donor_transfer(empty, &trial, 1., LP),
        Err(InventoryError::InsufficientSupply { species: 0, .. })
    ));
}

#[test]
fn amount_and_fraction_extrema_match_extent_interval_at_two_feed_scales() {
    // A + B -> C gives n=(2-z,1-z,z)*scale, z in [0,1].
    let system = Stoichiometry::new(&matrix([[-1., -1., 1.]]), &[0; 3], CHEM).unwrap();
    for scale in [1., 7.] {
        let feed = [2. * scale, scale, 0.];
        let inventory = Inventory {
            balances: system.balances(),
            totals_mol: &system.feed_balances(&feed).unwrap(),
            feed_total_mol: 3. * scale,
            supported: &[true; 3],
        };
        for (quantity, minimum, maximum) in [
            (
                Quantity::Amount,
                [scale, 0., 0.],
                [2. * scale, scale, scale],
            ),
            (
                Quantity::Fraction { floor: 0. },
                [0.5, 0., 0.],
                [2. / 3., 1. / 3., 0.5],
            ),
            (
                Quantity::Fraction { floor: 0.01 },
                [0.505, 0.01, 0.01],
                [1.99 / 3., 0.98 / 3., 0.97 / 2.],
            ),
        ] {
            let bounds = inventory_bounds(inventory, &[0, 1, 2], quantity, LP).unwrap();
            for r in bounds.bounds {
                let i = r.species;
                for (e, want, sign) in [
                    (r.minimum.unwrap(), minimum[i], 1.),
                    (r.maximum.unwrap(), maximum[i], -1.),
                ] {
                    close(e.value, want);
                    // Check the minimization dual independently in solver units.
                    // With no upper bounds its value is bᵀy + lowerᵀr.
                    let cert = &e.certificate;
                    let dual = match quantity {
                        Quantity::Amount => (2. * cert.y[0] + cert.y[1]) / 3.,
                        Quantity::Fraction { floor } => {
                            cert.y[2] + floor * cert.reduced_costs[..3].iter().sum::<f64>()
                        }
                    };
                    close(dual, sign * cert.x[i]);
                    assert!(cert.reduced_costs.iter().all(|&r| r >= -T));
                    assert!(e.max_residual <= T);
                    let state = e.amounts_mol.unwrap();
                    close(state[0] + state[2], 2. * scale);
                    close(state[1] + state[2], scale);
                }
            }
        }
    }
}

#[test]
fn signed_inventories_distinguish_limiting_fraction_ray_and_empty_finite_set() {
    let b = matrix([[1., -1.]]);
    for delta in [0., 1., 1e-10, 1e-12] {
        let inventory = Inventory {
            balances: &b,
            totals_mol: &[delta],
            feed_total_mol: 2. + delta,
            supported: &[true; 2],
        };
        let amount = inventory_bounds(inventory, &[1], Quantity::Amount, LP).unwrap();
        assert!(matches!(
            &amount.bounds[0].maximum,
            Err(InventoryError::Unbounded(_))
        ));
        let fraction = |floor| inventory_bounds(inventory, &[1], Quantity::Fraction { floor }, LP);
        let result = fraction(0.).unwrap();
        let point = result.finite_witness.unwrap();
        assert!(point[2] > 0.);
        close(point[0] - point[1], delta / (2. + delta) * point[2]);
        let bound = result.bounds[0].maximum.as_ref().unwrap();
        close(bound.value, 0.5);
        if delta == 0. {
            assert!(matches!(
                result.feasibility.unwrap().status,
                SimplexStatus::Unbounded { .. }
            ));
            close(
                fraction(0.5).unwrap().bounds[0]
                    .maximum
                    .as_ref()
                    .unwrap()
                    .value,
                0.5,
            );
        } else {
            assert_eq!(bound.witness[2], 0.);
            assert!(bound.amounts_mol.is_none());
            assert!(matches!(
                fraction(0.5),
                Err(InventoryError::NoFiniteAmount(_))
            ));
        }
    }
}

#[test]
fn zero_maximum_dual_support_and_infeasible_floor_are_distinct() {
    let inventory = Inventory {
        balances: &matrix([[1., 1., 0.], [0., 0., 1.]]),
        totals_mol: &[0., 2.],
        feed_total_mol: 2.,
        supported: &[true, false, true],
    };
    let results = inventory_bounds(inventory, &[0, 1], Quantity::Amount, LP).unwrap();
    assert!(!results.bounds[1].supported);
    let maximum = results.bounds[0].maximum.as_ref().unwrap();
    assert_eq!(maximum.value, 0.);
    same(
        maximum.conserved_functional.as_ref().unwrap(),
        &[1., 1., 0.],
    );
    assert!(matches!(
        inventory_bounds(inventory, &[2], Quantity::Fraction { floor: 0.1 }, LP),
        Err(InventoryError::Infeasible(_))
    ));
    let missing = Inventory {
        supported: &[true, true, false],
        ..inventory
    };
    let result = inventory_bounds(missing, &[0], Quantity::Amount, LP).unwrap();
    assert!(matches!(
        result.bounds[0].minimum,
        Err(InventoryError::Infeasible(_))
    ));
}

#[test]
fn dependent_donor_rows_and_unlimited_trial_directions() {
    let donors = Donors {
        balances: &matrix([[1., 1.], [2., 2.]]),
        charges: &[0, 0],
        available_mol: &matrix([[1., 0.], [0., 2.]]),
        feed_total_mol: 3.,
    };
    // Either species supplies the same conserved group.
    let t = donor_transfer(donors, &[1., 0.], 0., LP).unwrap();
    close(t.capacity_mol, 3.);
    same(&t.per_mole[0], &[1. / 3., 0.]);
    same(&t.per_mole[1], &[0., 2. / 3.]);
    let free = Donors {
        balances: &matrix([[1., -1.]]),
        ..donors
    };
    let Err(InventoryError::Unbounded(r)) = donor_transfer(free, &[0.5, 0.5], 0., LP) else {
        panic!()
    };
    let SimplexStatus::Unbounded { primal_ray } = r.status else {
        panic!()
    };
    assert!(*primal_ray.last().unwrap() > 0.);
    assert!(primal_ray[..4].iter().all(|&v| v == 0.));
}

#[test]
fn isolated_capacity_uses_the_smallest_supply_ratio() {
    let donors = Donors {
        balances: &Matrix::identity(2),
        charges: &[0, 0],
        available_mol: &matrix([[1., 0.], [0., 3.]]),
        feed_total_mol: 4.,
    };
    let transfer = donor_transfer(donors, &[0.5, 0.5], 0., LP).unwrap();
    close(transfer.capacity_mol, 2.);
    same(&transfer.per_mole[0], &[0.5, 0.]);
    same(&transfer.per_mole[1], &[0., 0.5]);
}

#[test]
fn non_dyadic_assemblage_tie_preserves_declaration_order() {
    // The middle column costs exactly as much as its two constituents.
    let cols = matrix([[1., 0.01, 0.], [0., 0.02, 1.]]);
    let solve = |cost| frozen_assemblage(&[1., 1.], &cols, &[-1., cost, -1.], LP).unwrap();
    same(&solve(-0.03).amounts_mol, &[1., 0., 1.]);
    same(&solve(-0.03 - 1e-11).amounts_mol, &[0.5, 50., 0.]);
}

#[test]
fn degenerate_basic_amount_is_zero_after_restoring_units() {
    let cols = matrix([[0.37, 0.01], [0.83, 0.05]]);
    let totals = [0.01, 0.05];
    let result = frozen_assemblage(&totals, &cols, &[], LP).unwrap();
    assert_eq!(result.amounts_mol, [0., 1.]);
    let inventory = Inventory {
        balances: &cols,
        totals_mol: &totals,
        feed_total_mol: 0.05,
        supported: &[true; 2],
    };
    let bounds = inventory_bounds(inventory, &[0], Quantity::Amount, LP).unwrap();
    for bound in bounds.bounds {
        for point in [bound.minimum.unwrap(), bound.maximum.unwrap()] {
            assert_eq!(point.value, 0.);
            assert_eq!(point.amounts_mol.unwrap(), [0., 1.]);
            assert!(point.max_residual <= LP.feasibility_tolerance);
        }
    }
}

#[test]
fn fraction_bounds_preserve_trace_alongside_major_components() {
    let identity = Matrix::from_fn(3, 3, |i, j| f64::from(i == j));
    for trace in [1e-15, 1e-300] {
        let totals = [0.5, 0.5, trace];
        let inventory = Inventory {
            balances: &identity,
            totals_mol: &totals,
            feed_total_mol: 1.,
            supported: &[true; 3],
        };
        let result =
            inventory_bounds(inventory, &[0, 1, 2], Quantity::Fraction { floor: 0. }, LP).unwrap();
        assert_eq!(result.tau_scale, 0.5);
        let sum = totals.iter().sum::<f64>();
        for (bound, amount) in result.bounds.into_iter().zip(totals) {
            for point in [bound.minimum.unwrap(), bound.maximum.unwrap()] {
                close(point.value / (amount / sum), 1.);
            }
        }
    }
}

#[test]
fn trace_ion_inventories_are_invariant_to_component_order() {
    // #639, mol. Only 2 H2O <=> H3O+ + OH- can change the inventory.
    let feed = [
        51.097897013980884,     // water
        5.0983985645729915,     // sodium-cation
        0.09990278192625576,    // potassium-cation
        0.056738956809674605,   // lithium-cation
        1.363811407212802e-06,  // magnesium-cation
        5.589626891971986e-07,  // calcium-cation
        1.1089338548814893e-07, // strontium-cation
        2.535964565915622e-06,  // barium-cation
        5.190898465620766,      // chloride-anion
        0.062101975497109295,   // bromide-anion
        0.0010245007275710729,  // sulfate-anion
        0.0,                    // hydronium-cation
        0.0,                    // hydroxide-anion
    ];
    let charges = [0, 1, 1, 1, 2, 2, 2, 2, -1, -1, -2, 1, -1];
    let total = feed.iter().sum::<f64>();
    let indices = std::array::from_fn::<_, 13, _>(|i| i);
    for order in [
        [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12],
        [12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0],
        [4, 5, 6, 7, 0, 1, 2, 3, 8, 9, 10, 11, 12],
        [0, 1, 2, 3, 8, 9, 10, 11, 12, 4, 5, 6, 7],
        [6, 0, 8, 4, 11, 2, 7, 10, 1, 12, 5, 9, 3],
    ] {
        let reaction = order.map(|i| match i {
            0 => -2.,
            11 | 12 => 1.,
            _ => 0.,
        });
        let system =
            Stoichiometry::new(&matrix([reaction]), &order.map(|i| charges[i]), CHEM).unwrap();
        let inventory = Inventory {
            balances: system.balances(),
            totals_mol: &system.feed_balances(&order.map(|i| feed[i])).unwrap(),
            feed_total_mol: total,
            supported: &[true; 13],
        };
        // Total moles are constant for all extents in [0, n_water/2].
        for (quantity, divisor) in [
            (Quantity::Amount, 1.),
            (Quantity::Fraction { floor: 0. }, total),
        ] {
            let bounds = inventory_bounds(inventory, &indices, quantity, LP).unwrap();
            assert_eq!(bounds.bounds.len(), order.len());
            for bound in bounds.bounds {
                let i = order[bound.species];
                let min = if i == 0 { 0. } else { feed[i] };
                let max = if i >= 11 { feed[0] / 2. } else { feed[i] };
                for (end, expected) in [(bound.minimum, min), (bound.maximum, max)] {
                    let end = end.unwrap();
                    assert!(end.max_residual <= T);
                    if expected == 0. {
                        close(end.value, 0.);
                        continue;
                    }
                    assert!(
                        (end.value - expected / divisor).abs() <= T * expected / divisor,
                        "species {i}: {} vs {}",
                        end.value,
                        expected / divisor
                    );
                }
            }
        }
    }
}
