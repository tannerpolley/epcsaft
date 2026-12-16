//! Localized charge response and the screened correction to bonded contacts.

use epcsaft_core::numerical_policy::CHARGE_FORM_FACTOR_SERIES_SWITCH;
use epcsaft_core::parameters::{ChargeCenter, ChargeChain, FixedParameters};
use epcsaft_core::{Failure, Parameters, Scalar};

/// Sinc and its variance. The second series avoids cancellation near zero.
pub fn link_response<S: Scalar>(t: S) -> (S, S) {
    let square = t * t;
    let cutoff = S::from_f64(CHARGE_FORM_FACTOR_SERIES_SWITCH.value);
    let limit = cutoff * cutoff;
    let denominator = S::select_less(square, limit, || S::ONE, || t);
    let h = t.sin() / denominator;
    let v = (S::ONE - h) * (S::ONE + h);
    let z = S::select_less(square, limit, || square, || S::ZERO);
    let (mut a, mut d) = (S::ZERO, S::ZERO);
    for r in (1..=10).rev() {
        let n = 2 * r;
        a = -z * (S::ONE + a) / S::from_f64((n * (n + 1)) as f64);
        d = z * (S::ONE - d) * S::from_f64(4.) / S::from_f64(((n + 1) * (n + 2)) as f64);
    }
    (
        S::select_less(square, limit, || S::ONE + a, || h),
        S::select_less(square, limit, || d, || v),
    )
}

/// One forward pass over a validated chain, with k in inverse angstroms.
pub fn chain_form_factor<S: Scalar>(chain: &ChargeChain, k: S) -> S {
    let weight = |center: &ChargeCenter| {
        let w = S::from_f64(center.numerator);
        if let Some(width) = center.gaussian_width {
            let t = k * S::from_f64(width);
            w * (S::from_f64(-0.5) * t * t).exp()
        } else {
            w
        }
    };
    let mut amplitude = weight(&chain.centers[0]);
    let mut variance = S::ZERO;
    for (j, link) in chain.links.iter().enumerate() {
        let (h, v) = link_response(k * S::from_f64(link.length));
        variance += v * amplitude * amplitude;
        amplitude = weight(&chain.centers[j + 1]) + h * amplitude;
    }
    amplitude /= S::from_f64(chain.denominator);
    amplitude * amplitude + variance / S::from_f64(chain.denominator * chain.denominator)
}

#[derive(Debug, Clone, Copy)]
pub struct ChargedContact<S> {
    pub distance: S,
    pub weight: S,
}

pub fn charged_contacts<S: Scalar>(
    p: &Parameters<S>,
    x: &[S],
    diameter: &[S],
    out: &mut Vec<ChargedContact<S>>,
) {
    out.clear();
    let Some(graph) = p
        .fixed
        .charge_graph
        .as_ref()
        .filter(|_| p.fixed.charged_chain())
    else {
        return;
    };
    for chain in &graph.chains {
        for (j, link) in chain.links.iter().enumerate() {
            let Some(bond) = link.charged_bond else {
                continue;
            };
            let a = chain.centers[j].numerator / chain.denominator;
            let b = chain.centers[j + 1].numerator / chain.denominator;
            out.push(ChargedContact {
                distance: (diameter[bond.first] + diameter[bond.second]) * S::from_f64(0.5),
                weight: x[chain.component] * S::from_f64(bond.count * a * b),
            });
        }
    }
}

pub fn charged_bond_energy<S: Scalar>(
    contacts: &[ChargedContact<S>],
    length: S,
    inverse: S,
    is_primitive_family: bool,
) -> S {
    let mut energy = S::ZERO;
    for &ChargedContact { distance, weight } in contacts {
        let s = inverse * distance;
        let departure = if is_primitive_family {
            let one = S::ONE + s;
            (s / one) * ((S::from_f64(2.) + s) / one)
        } else {
            -(-s).expm1()
        };
        energy -= weight * (length / distance) * departure;
    }
    energy
}

/// At zero ionic strength, a bond contributes x_owner sqrt(I).
/// None denotes unrestricted directions, Some denotes the union of supports.
pub fn charge_admissible(
    p: &FixedParameters,
    x_center: &[f64],
    order: usize,
    touches: Option<&[usize]>,
) -> Result<(), Failure> {
    if order == 0 || !p.charged_chain() {
        return Ok(());
    }
    let touched = |i| touches.is_none_or(|indices| indices.contains(&i));
    let mut ionic = false;
    for (i, &x) in x_center.iter().enumerate() {
        if p.charge_number[i] != 0 {
            if x > 0. {
                return Ok(());
            }
            ionic |= touched(i);
        }
    }
    if !ionic {
        return Ok(());
    }
    for chain in &p.charge_graph.as_ref().expect("charged chain").chains {
        if x_center[chain.component] == 0. && (order < 2 || !touched(chain.component)) {
            continue;
        }
        if chain.links.iter().enumerate().any(|(j, link)| {
            link.charged_bond.is_some()
                && chain.centers[j].numerator != 0.
                && chain.centers[j + 1].numerator != 0.
        }) {
            return Err(Failure::Unavailable {
                order,
                cause: "IonicInsertion".into(),
            });
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use epcsaft_core::parameters::{ChargeEnergy, ChargeGraph, ChargeLink, SegmentBond};
    use epcsaft_core::{Jet, Taylor, WiderFloat};
    use std::sync::Arc;

    fn chain() -> ChargeChain {
        ChargeChain {
            component: 0,
            denominator: 3.,
            centers: [2., -2.]
                .map(|numerator| ChargeCenter {
                    numerator,
                    ..Default::default()
                })
                .into(),
            links: vec![ChargeLink {
                length: 1.,
                charged_bond: Some(SegmentBond {
                    first: 1,
                    second: 2,
                    count: 1.5,
                }),
            }],
        }
    }

    #[test]
    fn rational_gaussian_sequence_matches_pair_sum() {
        let mut c = chain();
        for i in 2..16 {
            c.centers.push(ChargeCenter {
                numerator: if i % 2 == 0 { 2. } else { -2. },
                gaussian_width: Some(0.2 + i as f64 * 0.003),
                row: i,
            });
            c.links.push(ChargeLink {
                length: 1.7 + i as f64 * 0.01,
                charged_bond: None,
            });
        }
        let cutoff = CHARGE_FORM_FACTOR_SERIES_SWITCH.value;
        for k in [0., 0.01, cutoff.next_down(), cutoff, cutoff.next_up(), -1.5] {
            let w = |i: usize| {
                let center = &c.centers[i];
                center.numerator / c.denominator
                    * (-0.5 * (k * center.gaussian_width.unwrap_or_default()).powi(2)).exp()
            };
            let mut expected = 0.;
            for i in 0..c.centers.len() {
                expected += w(i).powi(2);
                let mut product = 1.;
                for j in i + 1..c.centers.len() {
                    let t = k * c.links[j - 1].length;
                    if t != 0. {
                        product *= t.sin() / t;
                    }
                    expected += 2. * w(i) * w(j) * product;
                }
            }
            let tolerance = 1e-12 * c.centers.len() as f64;
            assert!((chain_form_factor(&c, k) - expected).abs() <= tolerance);
        }
    }

    #[test]
    fn neutral_curvature_survives_cancellation() {
        let c = chain();
        let k = 1e-15;
        let tolerance = 1e-12;
        assert!((chain_form_factor(&c, k) / (k * k) - 4. / 27.).abs() < tolerance);
        let y = chain_form_factor(&c, Jet::<f64, 4>::seed(0., &[1., 1.]));
        assert!((y.lanes()[3] - 8. / 27.).abs() < tolerance);
        let y = chain_form_factor(
            &c,
            Taylor::<WiderFloat, 6>::seed(WiderFloat::ZERO, WiderFloat::ONE),
        );
        assert!((y.derivative(4).checked_f64().unwrap() + 8. / 45.).abs() < tolerance);
    }

    #[test]
    fn contacts_and_transverse_support() {
        let mut p = Parameters {
            fixed: Arc::new(FixedParameters {
                charge_graph: Some(Arc::new(ChargeGraph {
                    energy: ChargeEnergy::ChargedHardChain,
                    chains: vec![chain()],
                })),
                charge_number: vec![0, 1, -1, 0],
                ..Default::default()
            }),
            ..Default::default()
        };
        let mut out = vec![];
        let x = [1., 0., 0., 0.];
        charged_contacts(&p, &x, &[1., 3., 5.], &mut out);
        let tolerance = 1e-12;
        assert!((charged_bond_energy(&out, 6., 0.25, true) - 0.75).abs() < tolerance);
        assert!(
            (charged_bond_energy(&out, 6., 0.25, false) - (1. - (-1_f64).exp())).abs() < tolerance
        );
        let insertion = |order| {
            Err(Failure::Unavailable {
                order,
                cause: "IonicInsertion".into(),
            })
        };
        assert_eq!(charge_admissible(&p.fixed, &x, 1, None), insertion(1));
        assert_eq!(charge_admissible(&p.fixed, &x, 0, None), Ok(()));
        assert_eq!(charge_admissible(&p.fixed, &x, 5, Some(&[0, 3])), Ok(()));
        assert_eq!(
            charge_admissible(&p.fixed, &[0.8, 0.1, 0.1, 0.], 5, None),
            Ok(())
        );
        let absent = [0., 0., 0., 1.];
        assert_eq!(charge_admissible(&p.fixed, &absent, 1, None), Ok(()));
        assert_eq!(
            charge_admissible(&p.fixed, &absent, 2, Some(&[1, 2])),
            Ok(())
        );
        assert_eq!(
            charge_admissible(&p.fixed, &absent, 2, Some(&[0, 1, 2])),
            insertion(2)
        );
        let fixed = Arc::make_mut(&mut p.fixed);
        Arc::make_mut(fixed.charge_graph.as_mut().unwrap()).chains[0].centers[0].numerator = 0.;
        assert_eq!(charge_admissible(fixed, &x, 2, None), Ok(()));
        fixed.charge_graph = None;
        charged_contacts(&p, &x, &[], &mut out);
        assert!(out.is_empty());
    }
}
