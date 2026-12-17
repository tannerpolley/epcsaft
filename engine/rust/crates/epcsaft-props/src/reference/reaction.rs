//! Reaction standards use the density gauge ln(rho / (1 mol/m³)) + mu_res/RT.
use super::*;
use crate::workspace::{Cache, trace_probe, with_trace_span};
use epcsaft_core::identity::exact_zero_dot;
use std::{
    collections::BTreeMap,
    sync::{Arc, Mutex},
};

type ColumnKey = (usize, usize, Vec<usize>);
struct ReactionCenter {
    pressure: f64,
    groups: BTreeMap<usize, Vec<f64>>,
    states: Vec<Option<Arc<ReferenceState>>>,
    species: Vec<Option<f64>>,
    log_scale: f64,
    columns: Mutex<BTreeMap<ColumnKey, ReferenceDerivative>>,
}
struct ReactionBatch {
    rows: Vec<Arc<ReactionCenter>>,
    snapshots: Cache<Vec<ReactionDiagnostic>, 16>,
}

/// Maximum total order and the parameter slots needed by the consuming action.
/// The pair list is independent of first parameter columns.
pub struct ReferenceOrders<'a> {
    pub order: usize,
    pub parameters: &'a [usize],
    pub pairs: &'a [(usize, usize)],
    pub pressure_order: usize,
    pub temperature_order: usize,
}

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
        let pairs = parameters
            .iter()
            .enumerate()
            .flat_map(|(i, &a)| parameters[i..].iter().map(move |&b| (a, b)))
            .collect::<Vec<_>>();
        self.reaction_reference_actions(
            t,
            p,
            d,
            rows,
            ReferenceOrders {
                order,
                parameters,
                pairs: &pairs,
                pressure_order: order,
                temperature_order: order,
            },
        )
    }
    pub fn reaction_reference_actions(
        &self,
        t: f64,
        p: f64,
        d: &NeutralReferenceDeclaration,
        rows: &[ReactionReference],
        orders: ReferenceOrders<'_>,
    ) -> Result<Arc<Vec<ReactionDiagnostic>>, Failure> {
        let ReferenceOrders {
            order,
            parameters,
            pairs,
            pressure_order,
            temperature_order,
        } = orders;
        self.check_declaration(d, rows)?;
        require(
            positive(t)
                && positive(p)
                && order <= 4
                && pressure_order <= order
                && temperature_order <= order
                && parameters.iter().enumerate().all(|(i, &a)| {
                    a < self.active_parameters().len() && !parameters[..i].contains(&a)
                })
                && pairs
                    .iter()
                    .all(|(a, b)| parameters.contains(a) && parameters.contains(b)),
            "reference temperature, pressure, order or parameter",
        )?;
        let n = self.parameters().component_count();
        let s = d.solvent_index;
        let mut key = vec![
            t,
            if rows.iter().all(|r| r.reference_pressure_pa.is_some()) {
                0.
            } else {
                p
            },
            s as f64,
            d.standard_molality_mol_per_kg,
            d.species_reference.len() as f64,
        ];
        key.extend(&d.solute_molality_ratios);
        key.extend(d.species_reference.iter().map(|&c| c as u8 as f64));
        let header = key.len();
        for r in rows {
            key.extend(&r.stoichiometry);
            key.extend([
                r.reference_pressure_pa.unwrap_or(0.),
                r.source_basis as u8 as f64,
            ])
        }
        // The physical batch is independent of which partials a consumer asks
        // for. Newly requested columns extend it without closing the roots again.
        let batch = self.reaction_reference(&key, 0..0, || {
            trace_probe("reference_cache_miss", 1., 0);
            let prepare = |row: &ReactionReference| -> Result<ReactionCenter, Failure> {
                let pressure = row.reference_pressure_pa.unwrap_or(p);
                let group = |i| if d.pure_branch(i).is_some() { i } else { n };
                let mut groups = BTreeMap::new();
                for (i, &w) in row
                    .stoichiometry
                    .iter()
                    .enumerate()
                    .filter(|(_, w)| **w != 0.)
                {
                    groups.entry(group(i)).or_insert_with(|| vec![0.; n])[i] = w;
                }
                // A fixed reference does not follow changes in system pressure.
                // Cache each admitted solvent/pure state independently of order.
                let mut states = vec![None; n + 1];
                for (i, slot) in states.iter_mut().enumerate() {
                    let (component, branch) = if i == n {
                        (s, Branch::Liquid)
                    } else if let Some(b) = d.pure_branch(i) {
                        (i, b)
                    } else {
                        continue;
                    };
                    let center = [-t, pressure, component as f64, branch as u8 as f64];
                    let closed = self.reaction_reference(&center, 0..0, || {
                        Ok(self
                            .close_reference(t, pressure, &unit(n, component), branch)?
                            .admitted()
                            .cloned()
                            .map(Arc::new))
                    })?;
                    slot.clone_from(&closed);
                }
                let state = |i: usize| states[i].as_deref();
                let species = (0..n).map(|i| state(group(i))?.raw(i)).collect();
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
                Ok(ReactionCenter {
                    pressure,
                    groups,
                    states,
                    species,
                    log_scale,
                    columns: Mutex::default(),
                })
            };
            let rows = rows
                .iter()
                .enumerate()
                .map(|(i, row)| {
                    // In a mixed batch only the system-pressure rows move. Keep
                    // fixed rows available independently across Newton iterates.
                    if let Some(pressure) = row.reference_pressure_pa
                        && key[1] != 0.
                    {
                        let mut fixed = key[..header].to_vec();
                        fixed[1] = -pressure;
                        let start = header + i * (n + 2);
                        fixed.extend(&key[start..start + n + 2]);
                        self.reaction_reference(&fixed, 0..0, || prepare(row))
                    } else {
                        prepare(row).map(Arc::new)
                    }
                })
                .collect::<Result<_, _>>()?;
            Ok(ReactionBatch {
                rows,
                snapshots: Cache::default(),
            })
        })?;
        let mut request = vec![
            order as f64,
            temperature_order as f64,
            pressure_order as f64,
            parameters.len() as f64,
        ];
        request.extend(parameters.iter().map(|&a| a as f64));
        for &(a, b) in pairs {
            request.extend([a as f64, b as f64]);
        }
        batch.snapshots.get_or_compute(&request, 0..3, || {
            let mut lifts = BTreeMap::new();
            let mut result = Vec::with_capacity(rows.len());
            for (row, center) in rows.iter().zip(&batch.rows) {
                let pressure = center.pressure;
                let groups = &center.groups;
                let state = |i: usize| center.states[i].as_deref();
                let mut derivatives = vec![];
                let mut column = |nt: usize, np: usize, theta: &[usize]| -> Result<(), Failure> {
                    let key = (nt, np, theta.to_vec());
                    if let Some(hit) = center.columns.lock().unwrap().get(&key) {
                        derivatives.push(hit.clone());
                        return Ok(());
                    }
                    let fixed_pressure = np > 0 && row.reference_pressure_pa.is_some();
                    let absent = groups.len() == 1
                        && groups.contains_key(&n)
                        && state(n).is_some()
                        && theta
                            .iter()
                            .any(|&j| !self.reference_parameter_present(j, s, &row.stoichiometry));
                    let value = if fixed_pressure || absent {
                        Ok(0.)
                    } else {
                        with_trace_span("reference_column", || {
                            Ok(groups.iter().try_fold(0., |sum, (&i, weights)| {
                                let state = state(i).ok_or(Status::DensityUnavailable)?;
                                let lift = lifts
                                    .entry((pressure.to_bits(), i, nt, np, theta.to_vec()))
                                    .or_insert_with(|| {
                                        let mut dirs = vec![axis(n, 1., 0.); nt];
                                        dirs.extend(vec![axis(n, 0., 1.); np]);
                                        dirs.extend(theta.iter().map(|&i| self.parameter_axis(i)));
                                        self.reference_contraction(
                                            t,
                                            pressure,
                                            &state.composition,
                                            &dirs,
                                            &state.root,
                                        )
                                    });
                                let (a, _) = lift.as_ref().map_err(|s| *s)?(weights)?;
                                finite(sum + a).ok_or(Status::Nonfinite)
                            }))
                        })?
                    };
                    let column = ReferenceDerivative {
                        temperature_order: nt,
                        pressure_order: np,
                        parameters: theta.to_vec(),
                        value: value.ok(),
                        status: value.err().unwrap_or(Status::Available),
                    };
                    center.columns.lock().unwrap().insert(key, column.clone());
                    derivatives.push(column);
                    Ok(())
                };
                for degree in 0..=order {
                    for np in degree.saturating_sub(temperature_order)..=degree.min(pressure_order)
                    {
                        column(degree - np, np, &[])?
                    }
                    for &a in parameters {
                        for np in degree.saturating_sub(temperature_order + 1)
                            ..degree.min(pressure_order + 1)
                        {
                            column(degree - 1 - np, np, &[a])?
                        }
                        for &(_, b) in pairs.iter().filter(|&&(first, _)| first == a) {
                            for np in degree.saturating_sub(temperature_order + 2)
                                ..degree.saturating_sub(1).min(pressure_order + 1)
                            {
                                column(degree - 2 - np, np, &[a, b])?
                            }
                        }
                    }
                }

                result.push(ReactionDiagnostic {
                    reference_pressure_pa: pressure,
                    derivatives,
                    species: center.species.clone(),
                    log_scale: center.log_scale,
                });
            }
            Ok(Arc::new(result))
        })
    }
    // At a pure solvent center only the solvent and one insertion can
    // occur in a term. In particular dispersion k_ij multiplies x_i*x_j.
    fn reference_parameter_present(&self, j: usize, s: usize, weights: &[f64]) -> bool {
        use crate::ParameterFamily::*;
        let par = &self.active_parameters()[j];
        let n = weights.len();
        let present = |i: usize| i == s || weights[i] != 0.;
        par.indices.iter().any(|&i| match par.family {
            Kij | KijReciprocalTemperatureSlope => {
                let (a, b) = (i / n, i % n);
                (a == s && present(b)) || (b == s && present(a))
            }
            SigmaConstant | BornDiameter => present(i),
            SigmaTermAmplitude => present(self.parameters().fixed.sigma_term_component[i] as usize),
            DispersionEnergyOverK if self.parameters().dispersion_energy_over_k[i] > 0. => {
                present(i)
            }
            _ => true,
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
