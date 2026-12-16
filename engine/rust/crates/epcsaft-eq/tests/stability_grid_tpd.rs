use epcsaft_eq::{
    problem::PhaseKind::*,
    stability::{grid::*, tpd::*},
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

#[test]
fn count_and_scale_overflow() {
    assert_eq!(count(2, 4), Ok(10));
    assert_eq!(count(34, 34), Ok(14226520737620288370));
    assert_eq!(count(34, 35), Err(GridError::CountOverflow));
    assert_eq!(count(u64::MAX, 2), Err(GridError::CountOverflow));
    assert_eq!(
        Grid::new(&[0], &[0], u64::MAX, 1).unwrap_err(),
        GridError::ScaleOverflow
    );
    assert_eq!(
        Grid::new(&[0, 0], &[0, 1], 5, 5).unwrap_err(),
        GridError::Ceiling { attempts: 6 }
    );
}

#[test]
fn integer_nearest_matches_exhaustive_scan() {
    for z in [&[0, 0, 0][..], &[2, 2, -1, -1], &[0, 2, 3, -2, -1]] {
        let grid = Grid::new(z, &(0..z.len()).collect::<Vec<_>>(), 6, 1000).unwrap();
        let nodes = &grid.nodes;
        for point in nodes {
            assert_eq!(point.iter().sum::<u64>(), grid.scale);
            assert_eq!(
                point
                    .iter()
                    .zip(z)
                    .map(|(&a, &b)| a as i64 * i64::from(b))
                    .sum::<i64>(),
                0
            );
        }
        let distance = |i: usize, j: usize| {
            nodes[i]
                .iter()
                .zip(&nodes[j])
                .map(|(a, b)| a.abs_diff(*b))
                .sum::<u64>()
        };
        assert!(coverage(nodes, &vec![false; nodes.len()], grid.scale).is_none());
        for divisor in 1..=9 {
            let mask: Vec<_> = (0..nodes.len()).map(|i| i % divisor == 0).collect();
            let result = coverage(nodes, &mask, grid.scale).unwrap();
            let brute = (0..nodes.len())
                .map(|i| {
                    (0..nodes.len())
                        .step_by(divisor)
                        .map(|j| distance(i, j))
                        .min()
                        .unwrap()
                })
                .max()
                .unwrap();
            assert_eq!(result.distance, brute);
            assert_eq!(distance(result.gap, result.admitted), brute);
            assert!(mask[result.admitted]);
        }
    }
}

#[test]
fn coincident_pairs_and_raw_evidence_survive_refinement() {
    let grid = Grid::new(&[2, 2, -1, -1], &[0, 1, 2, 3], 2, 10).unwrap();
    assert_eq!((grid.attempts, grid.nodes.len()), (10, 9));
    assert_eq!(grid.nodes[0], [2, 0, 4, 0]);
    assert!(grid.nodes.contains(&vec![1, 1, 2, 2]));
    let schedule = Schedule::new(
        &[2, 2, -1, -1],
        &[(Liquid, &[0, 1, 2, 3]), (Liquid, &[0, 2])],
        2,
        11,
    )
    .unwrap();
    let result = schedule.search(10, |_, x| Some(-x[0]), |t| *t, Some(&mut |_| None));
    assert_eq!(result.rows[0].best, Some(0));
    assert_eq!(result.rows[1].indices, [0]);
    assert_eq!(result.trials.len(), 9);
    assert_eq!(result.trials[0], Some(Some(-1.0 / 3.0)));
    assert_eq!(result.refined, [(0, Some(None)), (0, None)]);
    assert_eq!(result.rows[0].coverage.unwrap().distance, 0);
}

#[test]
fn branch_specific_budget_keeps_missing_coverage() {
    let sides = [(Liquid, &[0, 1][..]), (Vapor, &[0, 1][..])];
    assert_eq!(
        Schedule::new(&[0, 0], &sides, 2, 5).unwrap_err(),
        GridError::Ceiling { attempts: 6 }
    );
    let schedule = Schedule::new(&[0, 0], &sides, 2, 6).unwrap();
    let result = schedule.search(1, |_, x| x[0], |&v| Some(v), Some(&mut |&v| v));
    assert_eq!(result.trials.len(), 6);
    assert_eq!(result.trials.iter().flatten().count(), 1);
    assert_eq!(result.rows[0].coverage.unwrap().distance, 4);
    assert!(result.rows[1].coverage.is_none());
    assert_eq!(result.refined, [(0, None)]);
}

// Native properties_support::neutral_binary, methane + ethane.
fn binary() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: vec!["methane".into(), "ethane".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for (i, (m, s, e, mass)) in [
        (1.0, 3.7039, 150.03, 16.043),
        (1.6069, 3.5206, 191.42, 30.07),
    ]
    .into_iter()
    .enumerate()
    {
        for (name, value, unit) in [
            ("charge_number", 0.0, "elementary-charge"),
            ("segment_count", m, "dimensionless"),
            ("sigma_constant", s, "angstrom"),
            ("dispersion_energy_over_k", e, "kelvin"),
            ("molar_mass", mass, "gram / mole"),
        ] {
            d.entries.push(ParameterEntry {
                identity: format!("{name}{i}"),
                index: vec![i],
                field: name.into(),
                magnitude: value,
                unit: unit.into(),
            });
        }
    }
    d.entries.push(ParameterEntry {
        identity: "k".into(),
        index: vec![1, 0],
        field: "k_ij".into(),
        magnitude: 0.0,
        unit: "dimensionless".into(),
    });
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[test]
fn vapor_feed_has_a_stationary_liquid_descent() {
    let model = binary();
    let feed = [0.9, 0.1];
    let mut plane = TangentPlane::from_feed(&model, 150.0, 1e5, Vapor, &feed, Vapor).unwrap();
    let same = plane.evaluate(&feed).unwrap();
    assert_eq!(same.tm, 0.0);
    assert_eq!(same.tpd, 0.0);
    plane.kind = Liquid;
    let result = plane.minimize(&[0.5, 0.5]);

    assert!(
        result.converged() && result.accepted_newton > 0,
        "{result:?}"
    );
    let p = result.point.unwrap();
    assert!(p.residual() <= 1e-12, "{p:?}");
    assert!(p.tm < 0.0 && p.tpd < 0.0 && p.density > same.density);
    assert!((p.tpd + p.w.iter().sum::<f64>().ln()).abs() <= 1e-12);
    assert!((p.project_plane(&[1.0, 1.0]).unwrap() + 1.0).abs() < 1e-12);
}

#[test]
fn unresolved_substitution_preserves_the_last_evaluated_point() {
    let model = binary();
    let mut plane = TangentPlane::from_feed(&model, 150.0, 1e5, Vapor, &[0.9, 0.1], Vapor).unwrap();
    // A vanishing substituted amount must not silently shrink the support.
    plane.d[0] = -1000.0;
    let result = plane.minimize(&[0.9, 0.1]);
    assert!(!result.converged());
    assert!(matches!(result.error, Some(TpdError::InvalidAmounts)));
    assert_eq!(result.point.unwrap().support, [0, 1]);
}
