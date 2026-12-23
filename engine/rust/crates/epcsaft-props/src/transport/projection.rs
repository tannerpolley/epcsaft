//! Restrict an admitted neutral EOS and its active coordinates to one species.
use super::{Issue, J};
use crate::{ActiveParameter, HelmholtzModel, ParameterFamily as F, parameters::Layout};
use epcsaft_core::{Parameters, parameters::TemperatureLaw};
use std::sync::Arc;

pub(crate) struct Projection {
    pub model: HelmholtzModel,
    pub theta: Vec<J>,
}

fn select<T: Clone>(values: &[T], map: &[usize]) -> Vec<T> {
    if values.is_empty() {
        return vec![];
    }
    map.iter().map(|&k| values[k].clone()).collect()
}

impl Projection {
    pub fn new(model: &HelmholtzModel, theta: &[J], i: usize) -> Result<Self, Issue> {
        let source = model.parameters();
        let f = &source.fixed;
        if f.groups.is_some()
            || f.charge_number.iter().any(|&z| z != 0)
            || !source.pathway_weight.is_empty()
            || f.charge_graph.is_some()
        {
            return Err(Issue::UnsupportedTransport);
        }
        let owned = |indices: &[i32]| {
            indices
                .iter()
                .enumerate()
                .filter_map(|(k, &j)| (j as usize == i).then_some(k))
                .collect::<Vec<_>>()
        };
        let sites = owned(&f.site_component);
        let terms = owned(&f.sigma_term_component);
        let pairs = sites
            .iter()
            .flat_map(|&a| sites.iter().map(move |&b| a * source.site_count() + b))
            .collect::<Vec<_>>();
        let diagonal = [i * source.component_count() + i];
        let mut p = Parameters::default();
        let g = Arc::make_mut(&mut p.fixed);
        macro_rules! copy { ($map:expr, $($field:ident),*)=>{$(g.$field=select(&f.$field,$map);)*} }
        copy!(
            &[i],
            charge_number,
            molar_mass_kg_per_mol,
            relative_permittivity,
            solvation_factor,
            permittivity_reference_temperature_k,
            dipole_scaling_dipole_unit2,
            polarizability_scaling_angstrom3,
            correlation_integral_parameter,
            dipole_count,
            quadrupole_count
        );
        copy!(
            &diagonal,
            k_ij_reference_temperature_k,
            k_ij_qq_declared,
            k_ij_mu_q_declared
        );
        copy!(
            &sites,
            site_ids,
            site_multiplicity,
            site_pathway,
            site_correction
        );
        copy!(&pairs, association_active);
        copy!(&terms, sigma_term_exponent, sigma_term_amplitude_identity);
        g.site_component = vec![0; sites.len()];
        g.sigma_term_component = vec![0; terms.len()];
        g.association_volume_scale = f.association_volume_scale;
        g.polar_family = f.polar_family;
        g.dipole_chain_policy = f.dipole_chain_policy;
        g.temperature_law_reference_k = f.temperature_law_reference_k.clone();
        g.temperature_law_term_law = f.temperature_law_term_law.clone();
        g.temperature_law_term_power = f.temperature_law_term_power.clone();
        g.temperature_law_coefficient_identity = f.temperature_law_coefficient_identity.clone();
        for &[target, slot, law] in &f.temperature_law_slot {
            let map = if target <= TemperatureLaw::Lij as i32 {
                &diagonal[..]
            } else {
                &pairs
            };
            if let Some(k) = map.iter().position(|&k| k == slot as usize) {
                g.temperature_law_slot.push([target, k as i32, law]);
            }
        }
        for mut rule in f.association_thermal_rule.iter().cloned() {
            let local = |slot: i32| {
                pairs
                    .iter()
                    .position(|&k| k == slot as usize)
                    .map_or(-1, |k| k as i32)
            };
            rule.edge = local(rule.edge);
            if rule.edge < 0 {
                continue;
            }
            for k in [
                &mut rule.mirror,
                &mut rule.first_self,
                &mut rule.second_self,
                &mut rule.volume_source,
            ] {
                *k = local(*k);
            }
            g.association_thermal_rule.push(rule);
        }
        let laws = (0..source.temperature_law_coefficient.len()).collect::<Vec<_>>();
        let map = |family: F| -> &[usize] {
            match family {
                F::SigmaTermAmplitude => &terms,
                F::TemperatureLawCoefficient => &laws,
                F::PermittivityTermCoefficient
                | F::CationPairMixing
                | F::CationTripleMixing
                | F::PathwayWeight => &[],
                F::BornCDielectric | F::IonicRegionRelativePermittivity => &[0],
                _ if family as usize >= F::Viscosity as usize => &[],
                _ => match family.layout() {
                    Layout::ComponentPair => &diagonal,
                    Layout::SitePair => &pairs,
                    _ => std::slice::from_ref(&i),
                },
            }
        };
        for family in F::ALL {
            let values = select(family.values(source), map(family));
            if !values.is_empty() {
                family.slots(&mut p, values.len()).copy_from_slice(&values);
            }
        }
        let mut active = vec![];
        let mut seeds = vec![];
        for (a, &seed) in model.active_parameters().iter().zip(theta) {
            let indices = map(a.family)
                .iter()
                .enumerate()
                .filter_map(|(k, j)| a.indices.contains(j).then_some(k))
                .collect::<Vec<_>>();
            if !indices.is_empty() {
                active.push(ActiveParameter {
                    family: a.family,
                    indices,
                });
                seeds.push(seed);
            }
        }
        let model = HelmholtzModel::with_options(p, active, None, model.solver_options().clone())
            .map_err(|_| Issue::InvalidTransportReference)?;
        Ok(Self {
            model,
            theta: seeds,
        })
    }
}
