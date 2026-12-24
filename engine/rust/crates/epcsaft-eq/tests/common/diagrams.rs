use epcsaft_eq::{
    characteristic::ContinuationOptions, continuation::ArclengthRequest, layout::Coordinate,
    problem::PhaseKind, *,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
#[path = "vlle.rs"]
mod vlle;

pub fn try_packet(ternary: bool) -> Option<HelmholtzModel> {
    try_packet_order(ternary, false)
}
pub fn try_packet_order(ternary: bool, reverse: bool) -> Option<HelmholtzModel> {
    let mut d = vlle::try_khudaida_document()?;
    d.component_ids.truncate(3);
    d.electrolyte_choice = "none".into();
    d.permittivity_choice = "none".into();
    d.ionic_dispersion_choice.clear();
    d.entries.retain_mut(|e| {
        if e.field.contains("permittivity")
            || e.field == "solvation_factor"
            || e.identity.starts_with("model/")
            || e.identity.contains("sodium")
            || e.identity.contains("chloride")
        {
            return false;
        }
        if ternary {
            return true;
        }
        if e.field.starts_with("association_") {
            if e.index.iter().any(|&i| i < 2) {
                return false;
            }
            for i in &mut e.index {
                *i -= 2;
            }
        } else if e.identity.contains("ethanol") {
            return false;
        } else if e.index[0] == 2 {
            e.index[0] = 1
        }
        true
    });
    if !ternary {
        d.component_ids.remove(1);
        d.site_ids.drain(0..2);
        d.site_component = vec![1, 1, 0, 0];
        d.site_multiplicity.truncate(4);
        if reverse {
            d.component_ids.reverse();
            for i in &mut d.site_component {
                *i = 1 - *i;
            }
            for e in &mut d.entries {
                if e.field.starts_with("association_") {
                    continue;
                }
                let start = usize::from(e.field.starts_with("sigma_term_"));
                for i in &mut e.index[start..] {
                    *i = 1 - *i;
                }
            }
        }
    }
    Some(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}
/// Gross 2002 A1 (ethanol/water) and C2 (ethanol/n-butane).
pub fn gross(ids: &[usize]) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: ids
            .iter()
            .map(|&i| ["ethanol", "water", "butane"][i].to_string())
            .collect(),
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude, unit: &str| {
        d.entries.push(ParameterEntry {
            field: field.into(),
            identity: if field == "association_combining_rule" {
                "wolbach-sandler".into()
            } else {
                format!("{field}{index:?}")
            },
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        })
    };
    for (i, &id) in ids.iter().enumerate() {
        add("charge_number", &[i], 0., "elementary-charge");
        add(
            "molar_mass",
            &[i],
            [0.04606844, 0.01801528, 0.0581222][id],
            "kilogram / mole",
        );
        add(
            "segment_count",
            &[i],
            [2.3827, 1.0656, 2.3316][id],
            "dimensionless",
        );
        add(
            "sigma_constant",
            &[i],
            [3.1771, 3.0007, 3.7086][id],
            "angstrom",
        );
        add(
            "dispersion_energy_over_k",
            &[i],
            [198.24, 366.51, 222.88][id],
            "kelvin",
        );
        if id == 2 {
            continue;
        }
        let j = d.site_component.len();
        d.site_component.extend([i as i32, i as i32]);
        d.site_multiplicity.extend([1, 1]);
        d.site_ids.extend([format!("a{i}"), format!("b{i}")]);
        add(
            "association_energy_over_k",
            &[j, j + 1],
            [2653.4, 2500.7][id],
            "kelvin",
        );
        add(
            "association_volume",
            &[j, j + 1],
            [0.032384, 0.034868][id],
            "dimensionless",
        );
    }
    if ids.len() == 2 {
        add(
            "k_ij",
            &[0, 1],
            if ids.contains(&2) { 0.028 } else { 0. },
            "dimensionless",
        );
    }
    if d.site_ids.len() == 4 {
        for (i, j) in [(0, 3), (2, 1)] {
            add(
                "association_combining_rule",
                &[i, j, 0, 1, 2, 3],
                0.,
                "dimensionless",
            );
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
pub fn phase(kind: PhaseKind, x: f64, density: f64) -> PhaseSeed {
    PhaseSeed {
        kind,
        composition: vec![x, 1. - x],
        density,
    }
}
pub fn opts(axis: Coordinate, target: f64) -> LineOptions {
    LineOptions {
        floor: 1e-5,
        monitor: None,
        arc: ArclengthRequest {
            options: ContinuationOptions {
                initial_step: 0.05,
                minimum_step: 1e-6,
                max_steps: 100,
                max_retries_per_step: 10,
                envelope_max_log_step: 0.05,
                envelope_straddle: 0.01,
            },
            maximum_step: 0.05,
            resolution: 1e-6,
            max_refinements: 32,
            initial_axis: axis,
            sign: 1.,
            temperature: [200., 800.],
            pressure: [1e3, 1e8],
            target: Some((axis, target)),
            straddle: false,
        },
    }
}
pub fn same(x: f64, y: f64) {
    assert!(
        (x - y).abs() <= 1e-12_f64.max(1e-10 * y.abs()),
        "{x} vs {y}"
    );
}
pub fn try_lower() -> Option<HelmholtzModel> {
    try_lower_order(false)
}
pub fn try_lower_order(reverse: bool) -> Option<HelmholtzModel> {
    let m = try_packet_order(false, reverse)?;
    let mut p = m.parameters().clone();
    std::sync::Arc::make_mut(&mut p.fixed).k_ij_reference_temperature_k = vec![0., 416., 416., 0.];
    p.k_ij_reciprocal_temperature_slope = vec![0., -200., -200., 0.];
    Some(HelmholtzModel::new(p, vec![]).unwrap())
}
pub fn try_packet_pure(i: usize) -> Option<HelmholtzModel> {
    let mut d = vlle::try_khudaida_document()?;
    let name = d.component_ids[i].clone();
    d.component_ids = vec![name.clone()];
    d.electrolyte_choice = "none".into();
    d.permittivity_choice = "none".into();
    d.ionic_dispersion_choice.clear();
    d.entries.retain_mut(|e| {
        if e.identity.starts_with(&format!("component/{name}/"))
            && !e.field.contains("permittivity")
            && e.field != "solvation_factor"
        {
            *e.index.last_mut().unwrap() = 0;
            true
        } else if e.identity.starts_with(&format!("association/{name}/")) {
            e.index = vec![0, 1];
            true
        } else {
            false
        }
    });
    d.site_ids.retain(|s| s.starts_with(&name));
    d.site_component = vec![0, 0];
    d.site_multiplicity.truncate(2);
    Some(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}

pub fn diagram_options(monitored: bool) -> DiagramOptions {
    let mut line = opts(Coordinate::Lever(0), 0.);
    line.arc.target = None;
    line.arc.maximum_step = 0.2;
    line.arc.options.max_steps = 1000;
    line.monitor = monitored.then_some(MonitorOptions {
        cadence: 1,
        searches: 10000,
        trials: 100000,
        phases: None,
    });
    DiagramOptions {
        line,
        feeds: vec![],
        seeds: vec![],
        discovery: Default::default(),
        max_searches: 10,
        max_branches: 30,
    }
}
pub fn packet_triple() -> DiagramSeed {
    use PhaseKind::*;
    DiagramSeed {
        temperature: 364.2,
        pressure: 98214.,
        phases: vec![
            phase(Liquid, 0.65, 23000.),
            phase(Liquid, 0.975, 49000.),
            phase(Vapor, 0.73, 33.),
        ],
    }
}

pub fn try_binary_with_pure() -> Option<(HelmholtzModel, [HelmholtzModel; 2])> {
    Some((
        try_packet(false)?,
        [try_packet_pure(0)?, try_packet_pure(2)?],
    ))
}
