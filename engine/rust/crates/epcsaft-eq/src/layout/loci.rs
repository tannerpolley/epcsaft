use super::*;
pub(super) fn validate_condition(
    phases: &[PhaseSpec],
    a: &DeclaredInputs,
    composition: &[f64],
    c: &Condition,
    locus: bool,
) -> Result<()> {
    let n = a.species.len();
    let t = a.specification.temperature.is_free();
    let p = a.specification.pressure.is_free();
    let support = &phases[0].support;
    let incipient = phases.len() == 2
        && phases[1].support == *support
        && phases.iter().any(|s| s.amount == AmountKind::Pinned(0.0))
        && phases.iter().any(|s| s.amount == AmountKind::Free);
    match c {
        Condition::Critical {
            density_guess,
            mode_guess,
        }
        | Condition::Spinodal {
            density_guess,
            mode_guess,
            ..
        } => {
            require(
                ((locus
                    && matches!(c, Condition::Critical { .. })
                    && (phases.len() == 1 || (incipient && n == 2 && t && p)))
                    || (!locus
                        && p
                        && t == matches!(c, Condition::Critical { .. })
                        && phases.len() == 1))
                    && support.len() == n
                    && composition.iter().copied().all(positive)
                    && positive(*density_guess)
                    && (mode_guess.is_empty()
                        || (mode_guess.len() == n && mode_guess.iter().all(|v| v.is_finite()))),
                "invalid mode condition",
            )?;
            if let Condition::Spinodal { density_nodes, .. } = c {
                require(
                    n >= 2
                        && density_nodes.len() >= 2
                        && density_nodes.iter().copied().all(positive)
                        && density_nodes.windows(2).all(|w| w[0] < w[1]),
                    "invalid spinodal density scan",
                )?;
            }
            Ok(())
        }
        Condition::Envelope { coordinate, target } => require(
            incipient
                && t
                && p
                && target.is_finite()
                && !matches!(coordinate,EnvelopeCoordinate::LogK(i) if !support.contains(i)),
            "invalid envelope",
        ),
        Condition::Azeotrope => require(
            ((incipient && phases[0].kind != phases[1].kind)
                || (phases.len() == 3
                    && phases[..2]
                        .iter()
                        .all(|s| s.amount == AmountKind::Free && s.kind == PhaseKind::Liquid)
                    && phases[2].kind == PhaseKind::Vapor
                    && phases[2].amount == AmountKind::Pinned(0.)))
                && (2..=3).contains(&n)
                && phases.iter().all(|s| s.support == *support)
                && support.len() == n
                && composition.iter().copied().all(positive),
            "invalid azeotrope",
        ),
    }
}

/// Composition levers are displacements in mole fraction from the seed.
/// Total amount is fixed. The last species closes the simplex.
#[derive(Clone, Copy)]
pub(crate) struct Locus {
    pub floor: f64,
    pub section: Option<Coordinate>,
}

impl Locus {
    pub(crate) fn validate(
        self,
        top: &DeclaredTopology,
        a: &DeclaredInputs,
        z: &[f64],
        condition: Option<&Condition>,
    ) -> Result<()> {
        let n = z.len();
        let phases = top.phases();
        require(
            a.model == ModelKind::Helmholtz
                && a.specification.targets.is_empty()
                && a.species.iter().all(|s| s.charge == 0)
                && a.reactions.is_empty()
                && a.solids.is_empty()
                && a.loading.is_none()
                && a.source_reference.is_none()
                && a.prescribed_liquid_composition.is_none()
                && top.titrants.is_empty()
                && top.compartments.is_empty()
                && a.feed.kind == FeedKind::Amounts
                && (2..=3).contains(&n)
                && positive(self.floor)
                && self.floor * (n as f64) < 1.
                && z.iter().all(|x| *x >= self.floor)
                && phases[0].amount == AmountKind::Free
                && phases[1..]
                    .iter()
                    .all(|f| f.amount == AmountKind::Pinned(0.))
                && phases.iter().all(|f| f.support.iter().copied().eq(0..n)),
            "invalid locus chart",
        )?;
        if let Some(c) = condition {
            require(
                matches!(c, Condition::Critical { .. }),
                "invalid locus condition",
            )?;
            validate_condition(phases, a, z, c, true)?;
        }
        let released = usize::from(a.specification.temperature.is_free())
            + usize::from(a.specification.pressure.is_free())
            + n
            - 1;
        require(
            released
                == phases.len() - 1
                    + 2 * usize::from(condition.is_some())
                    + usize::from(self.section.is_some()),
            "locus degrees of freedom",
        )
    }

    pub(crate) fn install(
        self,
        layout: &mut Layout,
        a: &DeclaredInputs,
        z: &[f64],
        total: f64,
    ) -> Result<crate::declared::PathCell> {
        use crate::declared::{AffineLever, PathCell, Section};
        let n = z.len();
        let mut levers = vec![];
        for i in 0..n - 1 {
            let mut direction = vec![0.; n];
            direction[i] = total;
            direction[n - 1] = -total;
            levers.push(AffineLever {
                direction,
                bounds: [self.floor - z[i], 1. - (n - 1) as f64 * self.floor - z[i]],
                composition: true,
            });
            layout
                .columns
                .insert(layout.primal_size, Coordinate::Lever(i));
            layout.primal_size += 1;
        }
        let width = layout.unknown_count();
        let mut section = Section {
            normal: vec![0.; width],
            origin: vec![0.; width],
        };
        if let Some(axis) = self.section {
            let j = layout
                .column(axis)
                .ok_or_else(|| DeclaredError::InvalidInput("absent section axis".into()))?;
            let value = match axis {
                Coordinate::Lever(_) => 0.,
                Coordinate::LogMoleFraction {
                    phase: 0,
                    species: 2,
                } if n == 3 => z[2].ln(),
                Coordinate::Temperature => a.specification.temperature.seed().unwrap_or(300.),
                Coordinate::Pressure => a.specification.pressure.seed().unwrap_or(1e5),
                _ => return Err(DeclaredError::InvalidInput("invalid locus section".into())),
            };
            section.normal[j] = 1. / value.max(1.);
            section.origin[j] = value;
            layout.section = Some(layout.rows.len());
            layout.rows.push(Row {
                kind: RowKind::EnvelopeCondition,
                phase: 0,
                index: 0,
            });
        }
        require(layout.rows.len() == width, "non-square locus")?;
        Ok(PathCell {
            composition_floor: Some(self.floor),
            levers,
            ties: vec![],
            section,
            physical: a.specification.clone(),
            targets: vec![],
            provisional: false,
        })
    }
}
