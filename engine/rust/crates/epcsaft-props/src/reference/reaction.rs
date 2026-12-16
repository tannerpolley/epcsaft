//! Reaction standards use the density gauge ln(rho / (1 mol/m³)) + mu_res/RT.
use super::*;
use epcsaft_core::identity::exact_zero_dot;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpeciesReference {
    InfiniteDilution,
    PureLiquid,
    PureGas,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceSourceBasis {
    RawMoleFractionInfiniteDilution,
    CommonMolalityInfiniteDilution,
}
#[derive(Clone, Debug)]
pub struct NeutralReferenceDeclaration {
    pub solvent_index: usize,
    pub solute_molality_ratios: Vec<f64>,
    pub standard_molality_mol_per_kg: f64,
    pub species_reference: Vec<SpeciesReference>,
}
#[derive(Clone, Debug)]
pub struct ReactionReference {
    pub stoichiometry: Vec<f64>,
    pub reference_pressure_pa: Option<f64>,
    pub source_basis: ReferenceSourceBasis,
}
#[derive(Clone, Debug)]
pub struct ReferenceDerivative {
    pub temperature_order: usize,
    pub pressure_order: usize,
    pub parameters: Vec<usize>,
    pub value: Option<f64>,
    pub status: Status,
}
#[derive(Clone, Debug)]
pub struct ReactionDiagnostic {
    pub reference_pressure_pa: f64,
    pub derivatives: Vec<ReferenceDerivative>,
    pub species: Vec<Option<f64>>,
    pub log_scale: f64,
}
#[derive(Clone, Debug)]
pub struct ReferenceTaylor {
    /// Ordinary Taylor coefficients of molar volume, including the center.
    pub volume: Vec<Option<f64>>,
    /// Ordinary coefficients of the reaction contraction, divided by k!.
    pub contraction: Vec<Option<f64>>,
    pub status: Vec<Status>,
}
#[derive(Clone, Debug)]
pub struct SpeciesActivities {
    pub log_activities: Vec<Option<f64>>,
    pub activities: Vec<Option<f64>>,
}

impl NeutralReferenceDeclaration {
    // The solvent liquid and all dilute insertions share one pressure center.
    fn pure_branch(&self, i: usize) -> Option<Branch> {
        match self.species_reference.get(i) {
            Some(SpeciesReference::PureGas) => Some(Branch::Vapor),
            Some(SpeciesReference::PureLiquid) if i != self.solvent_index => Some(Branch::Liquid),
            _ => None,
        }
    }
}
impl HelmholtzModel {
    pub fn reference_taylor(
        &self,
        state: &ReferenceState,
        weights: &[f64],
        d: &Direction,
        order: usize,
    ) -> Result<ReferenceTaylor, Failure> {
        let (t, p, x) = (state.temperature, state.pressure, &state.composition);
        require(
            order <= 4
                && state.owner.ptr_eq(&self.identity())
                && d.composition.iter().all(|&a| a == 0.)
                && weights.len() == x.len()
                && weights.iter().all(|a| a.is_finite()),
            "reference point or order",
        )?;
        let mut d = d.clone();
        if d.composition.is_empty() {
            d.composition.resize(x.len(), 0.)
        }
        self.validate_actions(t, p, x, &[], std::slice::from_ref(&d), false)?;
        let mut out = ReferenceTaylor {
            volume: vec![],
            contraction: vec![],
            status: vec![],
        };
        for k in 0..=order {
            let v = self.reference_partials(t, p, x, &vec![d.clone(); k], &state.root, weights);
            let factorial = (1..=k).product::<usize>() as f64;
            out.status.push(v.err().unwrap_or(Status::Available));
            out.contraction.push(v.ok().map(|(a, _)| a / factorial));
            out.volume.push(v.ok().map(|(_, b)| b / factorial));
        }
        Ok(out)
    }
    fn check_declaration(
        &self,
        d: &NeutralReferenceDeclaration,
        rows: &[ReactionReference],
    ) -> Result<(), Failure> {
        let n = self.parameters().component_count();
        let f = &self.parameters().fixed;
        let s = d.solvent_index;
        require(
            s < n
                && f.charge_number[s] == 0
                && f.molar_mass_kg_per_mol.get(s).is_some_and(|&v| positive(v))
                && positive(d.standard_molality_mol_per_kg),
            "neutral solvent, positive mass and standard molality required",
        )?;
        let z = f
            .charge_number
            .iter()
            .map(|&a| f64::from(a))
            .collect::<Vec<_>>();
        require(
            d.solute_molality_ratios.len() == n
                && d.solute_molality_ratios
                    .iter()
                    .enumerate()
                    .all(|(i, &a)| if i == s { a == 0. } else { positive(a) })
                && exact_zero_dot(&d.solute_molality_ratios, &z)?,
            "neutral reference molality ratios",
        )?;
        require(
            d.species_reference.is_empty()
                || (d.species_reference.len() == n
                    && d.species_reference
                        .iter()
                        .zip(&z)
                        .all(|(&c, &z)| c == SpeciesReference::InfiniteDilution || z == 0.)),
            "pure reference species must be neutral",
        )?;
        let mixed = (0..n).any(|i| d.pure_branch(i).is_some());
        for row in rows {
            require(
                row.reference_pressure_pa.is_none_or(positive)
                    && row.stoichiometry.len() == n
                    && row.stoichiometry.iter().all(|v| v.is_finite())
                    && exact_zero_dot(&row.stoichiometry, &z)?,
                "exact charge-balanced reaction and positive pressure required",
            )?;
            require(
                !mixed || row.source_basis == ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
                "mixed species references require raw mole fractions",
            )?;
        }
        Ok(())
    }
    pub fn reaction_references(
        &self,
        t: f64,
        p: f64,
        d: &NeutralReferenceDeclaration,
        rows: &[ReactionReference],
        order: usize,
    ) -> Result<Arc<Vec<ReactionDiagnostic>>, Failure> {
        self.reaction_references_with_parameters(t, p, d, rows, order, &[])
    }
    pub fn reaction_references_with_parameters(
        &self,
        t: f64,
        p: f64,
        d: &NeutralReferenceDeclaration,
        rows: &[ReactionReference],
        order: usize,
        parameters: &[usize],
    ) -> Result<Arc<Vec<ReactionDiagnostic>>, Failure> {
        self.check_declaration(d, rows)?;
        require(
            positive(t)
                && positive(p)
                && order <= 4
                && parameters.iter().enumerate().all(|(i, &a)| {
                    a < self.active_parameters().len() && !parameters[..i].contains(&a)
                }),
            "reference temperature, pressure, order or parameter",
        )?;
        let n = self.parameters().component_count();
        let s = d.solvent_index;
        let mut key = vec![
            t,
            p,
            order as f64,
            s as f64,
            d.standard_molality_mol_per_kg,
            d.species_reference.len() as f64,
            parameters.len() as f64,
        ];
        key.extend(&d.solute_molality_ratios);
        key.extend(d.species_reference.iter().map(|&c| c as u8 as f64));
        key.extend(parameters.iter().map(|&i| i as f64));
        for r in rows {
            key.extend(&r.stoichiometry);
            key.extend([
                r.reference_pressure_pa.unwrap_or(0.),
                r.source_basis as u8 as f64,
            ])
        }
        self.reaction_reference(&key, 2..3, || {
            let mut traces = std::collections::BTreeMap::new();
            let mut result = vec![];
            for row in rows {
                let pressure = row.reference_pressure_pa.unwrap_or(p);
                let group = |i| if d.pure_branch(i).is_some() { i } else { n };
                let mut groups = std::collections::BTreeMap::new();
                for (i, &w) in row
                    .stoichiometry
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| **w != 0.)
                {
                    groups.entry(group(i)).or_insert_with(|| vec![0.; n])[i] = w;
                }
                if let std::collections::btree_map::Entry::Vacant(slot) =
                    traces.entry(pressure.to_bits())
                {
                    let mut states = vec![None; n + 1];
                    states[n] = self
                        .close_reference(t, pressure, &unit(n, s), Branch::Liquid)?
                        .admitted()
                        .cloned();
                    for (i, state) in states.iter_mut().enumerate().take(n) {
                        let Some(b) = d.pure_branch(i) else { continue };
                        *state = self
                            .close_reference(t, pressure, &unit(n, i), b)?
                            .admitted()
                            .cloned()
                    }
                    slot.insert(states);
                }
                let states = &traces[&pressure.to_bits()];
                let species = (0..n).map(|i| states[group(i)].as_ref()?.raw(i)).collect();
                let mut derivatives = vec![];
                let mut column = |nt: usize, np: usize, theta: &[usize]| {
                    let mut dirs = vec![axis(n, 1., 0.); nt];
                    dirs.extend(vec![axis(n, 0., 1.); np]);
                    dirs.extend(theta.iter().map(|&i| self.parameter_axis(i)));
                    let value = if np > 0 && row.reference_pressure_pa.is_some() {
                        Ok(0.)
                    } else {
                        groups.iter().try_fold(0., |sum, (&i, weights)| {
                            let state = states[i].as_ref().ok_or(Status::DensityUnavailable)?;
                            let a = self.reference_column(
                                t,
                                pressure,
                                &state.composition,
                                &dirs,
                                &state.root,
                                weights,
                            )?;
                            finite(sum + a).ok_or(Status::Nonfinite)
                        })
                    };
                    derivatives.push(ReferenceDerivative {
                        temperature_order: nt,
                        pressure_order: np,
                        parameters: theta.to_vec(),
                        value: value.ok(),
                        status: value.err().unwrap_or(Status::Available),
                    })
                };
                for degree in 0..=order {
                    for np in 0..=degree {
                        column(degree - np, np, &[])
                    }
                    for (i, &a) in parameters.iter().enumerate() {
                        for np in 0..degree {
                            column(degree - 1 - np, np, &[a])
                        }
                        for &b in &parameters[i..] {
                            for np in 0..degree.saturating_sub(1) {
                                column(degree - 2 - np, np, &[a, b])
                            }
                        }
                    }
                }
                let log_scale =
                    if row.source_basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution {
                        row.stoichiometry
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| *i != s)
                            .map(|(_, v)| *v)
                            .sum::<f64>()
                            * (self.parameters().fixed.molar_mass_kg_per_mol[s]
                                * d.standard_molality_mol_per_kg)
                                .ln()
                    } else {
                        0.
                    };
                result.push(ReactionDiagnostic {
                    reference_pressure_pa: pressure,
                    derivatives,
                    species,
                    log_scale,
                })
            }
            Ok(result)
        })
    }
    pub fn species_activities(
        &self,
        state: &ReferenceState,
        references: &[Option<f64>],
        d: &NeutralReferenceDeclaration,
        basis: ReferenceSourceBasis,
    ) -> Result<SpeciesActivities, Failure> {
        let x = &state.composition;
        require(
            state.owner.ptr_eq(&self.identity())
                && references.len() == x.len()
                && d.solvent_index < x.len()
                && positive(d.standard_molality_mol_per_kg),
            "species reference mismatch",
        )?;
        let scale = if basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution {
            let m = self
                .parameters()
                .fixed
                .molar_mass_kg_per_mol
                .get(d.solvent_index)
                .copied()
                .ok_or_else(|| invalid("missing solvent mass"))?;
            require(
                positive(m) && self.parameters().fixed.charge_number[d.solvent_index] == 0,
                "neutral solvent mass",
            )?;
            (m * d.standard_molality_mol_per_kg).ln()
        } else {
            0.
        };
        let log_activities = x
            .iter()
            .enumerate()
            .map(|(i, &a)| {
                let reference = references[i]?;
                if a == 0. {
                    return Some(f64::NEG_INFINITY);
                }
                finite(
                    a.ln() + state.raw(i)?
                        - reference
                        - if i == d.solvent_index { 0. } else { scale },
                )
            })
            .collect::<Vec<_>>();
        let activities = log_activities
            .iter()
            .zip(x)
            .map(|(&v, &x)| finite(v?.exp()).filter(|&a| a > 0. || x == 0.))
            .collect();
        Ok(SpeciesActivities {
            log_activities,
            activities,
        })
    }
}
