//! Protocol v1 differential witnesses for admitted property models.
mod aqueous;
mod cases;
mod replay;
pub(crate) mod rows;

use crate::protocol::RequestCase;
use cases::Point;
use epcsaft_props::density::DensityBranch;
use std::fmt::Write;

pub(crate) fn digest(op: &str, fixture: &str, bytes: &[u8]) -> String {
    crate::sha256::digest([op.as_bytes(), b"\0", fixture.as_bytes(), b"\0", bytes].concat())
}
pub(crate) fn valid_payload(case: &RequestCase) -> bool {
    let [fixture, expected, hex] = case.payload.as_slice() else {
        return false;
    };
    if !hex.len().is_multiple_of(2)
        || !hex
            .bytes()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
    {
        return false;
    }
    let bytes = (0..hex.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap())
        .collect::<Vec<_>>();
    digest(&case.op, fixture, &bytes) == *expected
}

fn request(point: &Point, op: &str, order: u8) -> RequestCase {
    let fixture = format!("props.{}.v1", point.name);
    // Big-endian binary64 SI coordinates followed by a length-delimited property record.
    let mut bytes = vec![
        order,
        u8::from(point.branch == DensityBranch::Liquid),
        point.x.len() as u8,
    ];
    for a in [point.t, point.rho, point.p].iter().chain(&point.x) {
        bytes.extend(a.to_be_bytes());
    }
    let wire = point.record.clone().encode().unwrap();
    bytes.extend((wire.len() as u32).to_be_bytes());
    bytes.extend(wire.as_bytes());
    let mut hex = String::with_capacity(2 * bytes.len());
    for b in &bytes {
        write!(hex, "{b:02x}").unwrap();
    }
    let digest = digest(op, &fixture, &bytes);
    let id = format!("props.{}.{op}.{order}", point.name);
    let rows = rows::evaluate(&id, point, op, order);
    RequestCase {
        id,
        op: op.into(),
        payload: vec![fixture, digest, hex],
        rows,
    }
}

pub fn cases() -> Vec<RequestCase> {
    let mut out = vec![];
    for (name, ops) in [
        ("active", "admit_document model_parameters evaluate"),
        ("bad_unit", "admit_document"),
        ("pure", "density_bounds neutral_property state_pressure"),
        (
            "liquid",
            "density_root density_diagnostics state_at_pressure",
        ),
        ("vapor", "density_root state_at_pressure"),
        ("supercritical", "density_root state_at_pressure"),
        ("floor", "density_refine"),
        ("singular", "singular"),
        ("ideal", "state state_pressure calorics response"),
        (
            "binary",
            "evaluate phase_hessian isothermal_phase_hessian state_pressure state states log_fugacity_terms virial_coefficients virial_coefficient_actions contracted_energy_hessian repeated_direction_energy_gradient pressure_first_actions log_fugacity_amount_jacobian thermodynamic_factor",
        ),
        (
            "thermal",
            "state calorics response ideal_coverage ideal_properties reaction_log reaction_thermochemistry_density property_asl_record asl_pressure_chart",
        ),
        ("outside", "ideal_coverage unavailable"),
        ("association", "state evaluate"),
        ("pathway", "state"),
        ("polar", "state"),
        ("laws", "state"),
        ("local", "permittivity_series state"),
        ("suppression", "permittivity_series state"),
        ("msa", "state"),
        ("born", "state"),
        ("signed_zero", "property_asl_record"),
        ("paired", "state"),
        ("bond", "charge_form_factor refusal"),
        (
            "aqueous",
            "state permittivity_series reference_taylor infinite_dilution_reference solvent_reference solvent_activity pure_reference mixing_properties reaction_references formula_composition electrolyte_activity aqueous_ph apparent_properties henry_constants sechenov osmotic_pressure osmotic_actions ionic_reference_asl_record refusal",
        ),
    ] {
        let point = Point::new(name);
        for op in ops.split_whitespace() {
            out.push(request(&point, op, 0));
        }
    }
    for op in ["density_derivatives", "pressure_derivatives"] {
        replay::binary(&mut out, op, 0);
    }
    for order in 1..=5 {
        out.push(request(&Point::new("join"), "join", order));
    }
    for (op, limit) in [
        ("residual_energy_action", 6),
        ("density_actions", 3),
        ("pressure_actions", 3),
    ] {
        for order in 1..=limit {
            replay::binary(&mut out, op, order);
        }
    }
    for (op, observable, wider, scale) in aqueous::replay(&Point::new("aqueous")) {
        let id = format!("props.aqueous.{op}.0");
        let row = out
            .iter_mut()
            .find(|case| case.id == id)
            .unwrap()
            .rows
            .iter_mut()
            .find(|row| row.candidate.key.observable == observable)
            .unwrap();
        row.set_wider_replay(wider, scale);
    }
    out
}
