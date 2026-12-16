//! Replay pressure-chart witnesses through the actual ASL registration table.
use epcsaft_asl::ffi::{AmplExports, Arglist, Callback, funcadd_ASL};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_props::{
    ParameterFamily,
    actions::{PressureActionDirection, PropertyObservable::*},
    density::{DensityBranch, DensityRequest},
    surface::asl_record::*,
};
use std::{
    cell::RefCell,
    ffi::{CStr, CString, c_char, c_int, c_void},
    ptr::null_mut,
};

const PROPERTY: usize = 0;
const FIRST: usize = 1;
const CALORIC: usize = 2;
const CALORIC_FIRST: usize = 3;
const IONIC: usize = 4;
thread_local! {static CALLBACKS:RefCell<Vec<Callback>>=const{RefCell::new(vec![])};}
extern "C" fn register(
    _: *const c_char,
    f: Callback,
    _: c_int,
    _: c_int,
    _: *mut c_void,
    _: *mut AmplExports,
) {
    CALLBACKS.with_borrow_mut(|v| v.push(f));
}

struct Call {
    record: CString,
    q: Vec<f64>,
    fixed: Vec<c_char>,
    phase: usize,
    g: Vec<f64>,
    h: Vec<f64>,
}
impl Call {
    fn new(record: String, q: Vec<f64>, phase: usize) -> Self {
        let n = q.len();
        Self {
            record: CString::new(record).unwrap(),
            q,
            fixed: vec![0; n],
            phase,
            g: vec![9.; n],
            h: vec![9.; n * (n + 1) / 2],
        }
    }
    #[allow(unsafe_code)]
    fn call(&mut self, kind: usize, row: usize, order: usize) -> Result<f64, String> {
        let mut host = AmplExports {
            Addfunc: Some(register),
            ..Default::default()
        };
        CALLBACKS.with_borrow_mut(Vec::clear);
        // SAFETY: This initialized mock table stays live throughout the call.
        unsafe { funcadd_ASL(&mut host) };
        let f = CALLBACKS.with_borrow(|v| v[kind]);
        let nr = self.q.len() as c_int;
        let mut map: Vec<_> = (0..nr).chain([-1, -2, -3]).collect();
        let name = CString::new(row.to_string()).unwrap();
        let phase = CString::new(self.phase.to_string()).unwrap();
        let mut sa = [self.record.as_ptr(), name.as_ptr(), phase.as_ptr()];
        self.g.fill(9.);
        self.h.fill(9.);
        let mut args = Arglist {
            n: nr + if kind == IONIC { 2 } else { 3 },
            nr,
            at: map.as_mut_ptr(),
            ra: self.q.as_mut_ptr(),
            sa: sa.as_mut_ptr(),
            derivs: if order == 1 || order == 2 {
                self.g.as_mut_ptr()
            } else {
                null_mut()
            },
            hes: if order >= 2 {
                self.h.as_mut_ptr()
            } else {
                null_mut()
            },
            dig: self.fixed.as_mut_ptr(),
            AE: &mut host,
            ..Default::default()
        };
        // SAFETY: map, strings and numeric buffers have the declared widths.
        // Read the thread-local error before calling any other function.
        unsafe {
            let value = f(&mut args);
            if args.Errmsg.is_null() {
                assert!(value.is_finite());
                Ok(value)
            } else {
                assert!(value.is_nan());
                Err(CStr::from_ptr(args.Errmsg).to_str().unwrap().into())
            }
        }
    }
    fn read(&mut self, row: usize, order: usize) -> f64 {
        self.call(PROPERTY, row, order).unwrap()
    }
    fn refused(&mut self, row: usize, order: usize, cause: &str) {
        let message = self.call(PROPERTY, row, order).unwrap_err();
        assert!(message.contains(cause), "{message}");
    }
}
fn fixture() -> PropertyAslRecord {
    PropertyAslRecord::decode(include_str!(
        "../../../../tests/fixtures/asl/property.v5.txt"
    ))
    .unwrap()
}
fn add(d: &mut AslDocument, field: &str, index: &[usize], magnitude: f64, unit: &str) {
    d.entries.push(AslEntry {
        identity: format!("{field}/{index:?}"),
        field: field.into(),
        index: index.to_vec(),
        magnitude,
        unit: unit.into(),
    })
}
fn binary() -> PropertyAslRecord {
    let mut r = fixture();
    let thermal = r.model.calorics.as_mut().unwrap();
    thermal.component_intervals.truncate(2);
    let interval = &mut thermal.component_intervals[1][0];
    interval.coefficients[0] = 40.;
    interval.anchors = vec![300., 2000., 70.];
    let mut d = AslDocument {
        component_ids: vec!["A".into(), "B".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..2 {
        add(&mut d, "charge_number", &[i], 0., "elementary-charge");
        add(&mut d, "molar_mass", &[i], 30.07, "gram / mole");
        add(&mut d, "segment_count", &[i], 1.6069, "dimensionless");
        add(&mut d, "sigma_constant", &[i], 3.5206, "angstrom");
        add(&mut d, "dispersion_energy_over_k", &[i], 191.42, "kelvin");
    }
    add(&mut d, "k_ij", &[1, 0], 0., "dimensionless");
    r.model.document = d;
    r
}

// Match the native aqueous_electrolyte witness, including its two screening laws.
fn aqueous(msa: bool) -> PropertyAslRecord {
    let mut r = fixture();
    let d = &mut r.model.document;
    d.electrolyte_choice = if msa { "msa-born" } else { "born" }.into();
    d.permittivity_choice = "ion-specific-suppression".into();
    for item in &mut d.entries {
        let i = item.index[0];
        item.magnitude = match item.field.as_str() {
            "molar_mass" => 18.0153,
            "sigma_constant" => [2.7927, 2.8232, 2.756][i],
            "dispersion_energy_over_k" => [353.95, 230., 170.][i],
            "packing_diameter" | "debye_huckel_diameter" => [0., 2.484416, 2.42528][i],
            "k_ij" => match &item.index[..] {
                [1, 0] => -0.3,
                [2, 1] => 0.8,
                _ => 0.,
            },
            "association_energy_over_k" => 2425.7,
            "association_volume" => 0.04509,
            _ => item.magnitude,
        }
    }
    for i in 1..3 {
        add(d, "born_diameter", &[i], [0., 3.445, 4.1][i], "angstrom");
        add(
            d,
            "ion_suppression_coefficient",
            &[i],
            7.01,
            "dimensionless",
        );
        add(
            d,
            "molar_mass",
            &[i],
            [0., 22.98977, 35.4527][i],
            "gram / mole",
        );
    }
    for i in 0..3 {
        add(
            d,
            "solvation_factor",
            &[i],
            if i == 0 { 1.5 } else { 1. },
            "dimensionless",
        )
    }
    for (name, value) in [
        ("born_c_shell", 0.),
        ("born_c_dielectric", 0.),
        ("ionic_region_relative_permittivity", 8.),
    ] {
        add(d, name, &[], value, "dimensionless")
    }
    r
}
fn active(r: &mut PropertyAslRecord) {
    r.model.active_parameters.push(ActiveParameter {
        family: ParameterFamily::DispersionEnergyOverK as usize,
        indices: vec![0],
    })
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * a.abs().max(b.abs()), "{a} != {b}");
}

// The residual of Z - P/(rho RT) is an expected-zero dimensionless
// identity. Its natural scale is one, including for a dense liquid.
fn check_compressibility_identity(z: f64, rho: f64) {
    assert!((z - 1e5 / (rho * R * 300.)).abs() <= 1e-12);
}

#[test]
fn pressure_chart() {
    for msa in [false, true] {
        let mut call = Call::new(
            aqueous(msa).encode().unwrap(),
            vec![298.15, 1e5, 1., 0., 0.],
            0,
        );
        call.fixed[3..].fill(1);
        let value = call.read(3, 2);
        let before = (call.g.clone(), call.h.clone());
        assert_eq!(call.g[3..], [9.; 2]);
        assert_eq!(call.h[6..], [9.; 9]);
        call.fixed[3] = 0;
        call.refused(3, 1, "support_insertion:5:3");
        assert!(call.g[..4].iter().all(|v| v.is_nan()));
        assert_eq!(call.g[4], 9.);
        assert!(call.read(0, 1) > 0. && call.g[3].is_finite());
        call.refused(0, 3, "support_insertion:5:density");
        assert!(call.h[..10].iter().all(|v| v.is_nan()));
        assert_eq!(call.h[10..], [9.; 5]);
        call.fixed[3] = 1;
        assert_eq!(call.read(3, 2).to_bits(), value.to_bits());
        assert_eq!((call.g, call.h), before);
    }
}

#[test]
fn caloric_actions() {
    check_caloric_actions(191.42);
}

#[test]
fn caloric_actions_after_rebinding() {
    check_caloric_actions(192.42);
}

fn check_caloric_actions(energy: f64) {
    let mut r = binary();
    active(&mut r);
    let model = r
        .model
        .build_model()
        .unwrap()
        .with_active_values(&[energy])
        .unwrap();
    let mut call = Call::new(r.encode().unwrap(), vec![300., 1e6, 0.6, 1.4, energy], 1);
    let t = PressureActionDirection {
        temperature: 1.,
        composition: vec![0.; 2],
        ..Default::default()
    };
    let obs = [
        TotalEntropy,
        TotalIsobaricHeatCapacity,
        TotalIsochoricHeatCapacity,
        TotalGibbs,
    ];
    let direct = |axes: &[_]| {
        model
            .pressure_actions(300., 1e6, &[0.3, 0.7], DensityBranch::Vapor, &obs, axes)
            .unwrap()
            .results
    };
    let first = direct(std::slice::from_ref(&t));
    let second = direct(&[t.clone(), t]);
    assert!(call.read(0, 0) > 0.);
    close(
        first[3].value.unwrap(),
        call.read(1, 2) - 300. * first[0].value.unwrap(),
    );
    for k in 0..4 {
        let value = call.call(CALORIC_FIRST, k, 2).unwrap();
        close(value, first[k].value.unwrap());
        close(call.g[0], first[k].action.unwrap());
        assert!(call.h.iter().all(|v| v.is_nan()));
        let g = call.g.clone();
        assert_eq!(call.call(CALORIC, k, 2).unwrap(), value);
        assert_eq!(g, call.g);
        close(call.h[0], second[k].action.unwrap());
    }
    let h = call.h.clone();
    call.fixed[2] = 1;
    call.call(CALORIC, 3, 2).unwrap();
    for j in 0..5 {
        for i in 0..=j {
            let k = j * (j + 1) / 2 + i;
            assert_eq!(call.h[k], if i == 2 || j == 2 { 9. } else { h[k] });
        }
    }
    assert_ne!(call.g[4], 0.);
    let v = call.call(CALORIC, 3, 0).unwrap();
    call.q[4] += 1.;
    assert_ne!(call.call(CALORIC, 3, 0).unwrap(), v);
}

#[test]
fn caloric_availability() {
    for outside in [true, false] {
        let mut r = binary();
        if !outside {
            r.model.calorics = None
        }
        let mut call = Call::new(r.encode().unwrap(), vec![360., 1e5, 2., 3.], 1);
        for k in 0..4 {
            let e = call.call(CALORIC, k, 2).unwrap_err();
            assert!(
                e.contains(if outside {
                    "OutsideInterval"
                } else {
                    "MissingThermochemistry"
                }),
                "{e}"
            );
        }
        for k in [0, 2, 7] {
            call.read(k, 2);
        }
    }
}

#[test]
fn osmotic_availability() {
    let mut r = binary();
    r.solvent = Some("B".into());
    let model = r.model.build_model().unwrap();
    let mut call = Call::new(r.encode().unwrap(), vec![200., 1e5, 1., 1.], 0);
    call.refused(4, 2, "NoCrossing:4");
    close(call.read(6, 2), 0.5_f64.ln());
    assert!(call.read(5, 2) > 0.);
    call.refused(4, 0, "NoCrossing:");
    call.phase = 1;
    call.refused(6, 0, "liquid phase");
    call.phase = 0;
    call.q[2] = 0.;
    for p in [1.5, 2., 1e5] {
        call.q[1] = p;
        assert_eq!(call.read(4, 2), 0.);
        let root = model
            .density_root(
                200.,
                p,
                &[0., 1.],
                DensityRequest {
                    branch: DensityBranch::Liquid,
                    ..Default::default()
                },
            )
            .unwrap();
        let rt = R * 200.;
        close(
            call.h[5] - 2. * call.h[8] + call.h[9],
            rt * root.molar_density * (1. - rt / root.pressure_density_derivative),
        );
    }
}

#[test]
fn osmotic_unresolved() {
    let mut r = aqueous(false);
    r.model.solver_options[2] = f64::EPSILON.powi(2);
    r.solvent = Some("water".into());
    let mut call = Call::new(r.encode().unwrap(), vec![298.15, 5e7, 0.9, 0.05, 0.05], 0);
    call.refused(5, 0, "Unresolved:");
    assert!(call.read(6, 1) > 0. && call.read(7, 1) < 0.);
}

#[test]
fn response_availability() {
    for thermal in [true, false] {
        let mut r = if thermal { aqueous(false) } else { binary() };
        if thermal {
            r.model
                .document
                .entries
                .retain(|e| e.field != "molar_mass" || e.index != [1]);
        } else {
            r.model.calorics = None
        }
        let b = 2 + r.model.document.component_ids.len();
        let mut call = Call::new(
            r.encode().unwrap(),
            if thermal {
                vec![300., 1e5, 8., 1., 1.]
            } else {
                vec![300., 1e5, 2., 3.]
            },
            usize::from(!thermal),
        );
        call.refused(b, 0, "neutral solvent");
        let rho = call.read(0, 0);
        check_compressibility_identity(call.read(b + 3, 0), rho);
        call.refused(
            b + 4,
            2,
            if thermal {
                "MissingMolarMass"
            } else {
                "MissingThermochemistry"
            },
        );
        if thermal {
            call.read(b + 7, 2);
        } else {
            call.refused(b + 7, 2, "MissingThermochemistry")
        }
        for k in [3, 5, 6] {
            call.read(b + k, 2);
            assert!(call.h.iter().all(|v| v.is_finite()))
        }
    }
}

#[test]
fn ionic_reference_masks() {
    let wire = IonicReferenceAslRecord {
        model: aqueous(false).model,
        solvent_fractions: vec![1., 0., 0.],
        ions: [1, 2],
        stoichiometry: [1, 1],
    }
    .encode()
    .unwrap();
    let mut call = Call::new(wire, vec![298.15, 1e5], 0);
    let mut values = vec![];
    for ion in 0..2 {
        call.fixed.fill(0);
        let v = call.call(IONIC, ion, 0).unwrap();
        values.push(v);
        assert_eq!(v, call.call(IONIC, ion, 2).unwrap());
        let (g, h) = (call.g.clone(), call.h.clone());
        for mask in [[1, 0], [0, 1], [1, 1]] {
            call.fixed.copy_from_slice(&mask);
            assert_eq!(v, call.call(IONIC, ion, 2).unwrap());
            for j in 0..2 {
                assert_eq!(call.g[j], if mask[j] != 0 { 9. } else { g[j] });
                for i in 0..=j {
                    let k = j * (j + 1) / 2 + i;
                    assert_eq!(
                        call.h[k],
                        if mask[i] != 0 || mask[j] != 0 {
                            9.
                        } else {
                            h[k]
                        }
                    );
                }
            }
        }
    }
    assert_ne!(values[0], values[1]);
    call.q[1] *= 2.;
    assert_ne!(call.call(IONIC, 0, 0).unwrap(), values[0]);
}
#[test]
fn osmotic_work() {
    let mut r = aqueous(false);
    r.solvent = Some("water".into());
    active(&mut r);
    r.neutral_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    r.solids.push(SolidRow {
        name: "salt".into(),
        stoichiometry: vec![0., 1., 1.],
        reference_temperature: 298.15,
        temperature_min: 250.,
        temperature_max: 350.,
        standard_state_id: "analytic-source".into(),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(1e5),
            source_basis: 0,
        }),
        molar_volume_m3_per_mol: 2.7e-5,
        ..Default::default()
    });
    let model = r.model.build_model().unwrap();
    let mut call = Call::new(
        r.encode().unwrap(),
        vec![298.15, 5e7, 1.84, 0.08, 0.08, 353.95],
        0,
    );
    let solid = call.read(5, 2);
    close(call.g[1], 2.7e-5 / (R * 298.15) - 2. / 5e7);
    close(call.h[2], 2. / 5e7_f64.powi(2));
    assert!(call.read(8, 0) < 0.);
    let cv = call.read(7, 2);
    let h = call.h.clone();
    let pi = call.read(6, 0);
    assert!(cv > 0. && pi > 0. && cv != pi);
    assert_eq!(call.read(7, 2), cv);
    assert_eq!(call.h, h);
    call.q[5] += 1.;
    let changed = call.read(6, 0);
    assert_ne!(pi, changed);
    let modified = model.with_active_values(&[call.q[5]]).unwrap();
    let fresh = modified
        .osmotic_pressure(
            298.15,
            5e7,
            &[0.92, 0.04, 0.04],
            0,
            epcsaft_props::reference::OsmoticRequest::Exact,
        )
        .unwrap();
    close(changed, fresh.value().unwrap());
    assert_ne!(call.read(5, 0), solid);
    call.q[5] -= 1.;
    assert_eq!(call.read(6, 2), pi);
    let (g, h) = (call.g.clone(), call.h.clone());
    assert!(g[5] != 0. && h.iter().all(|a| a.is_finite()));
    assert_eq!(call.call(FIRST, 6, 2).unwrap(), pi);
    assert_eq!(g, call.g);
    assert!(call.h.iter().all(|v| v.is_nan()));
    call.fixed[0] = 1;
    call.fixed[3] = 1;
    assert_eq!(call.read(6, 2), pi);
    for j in 0..6 {
        for i in 0..=j {
            let k = j * (j + 1) / 2 + i;
            assert_eq!(
                call.h[k],
                if call.fixed[i] + call.fixed[j] > 0 {
                    9.
                } else {
                    h[k]
                }
            );
        }
    }
}

#[test]
fn pressure_center_counts() {
    let mut call = Call::new(
        fixture().encode().unwrap(),
        vec![300., 1e5, 0.9, 0.05, 0.05],
        0,
    );
    call.fixed[1..].fill(1);
    let v = call.call(FIRST, 2, 1).unwrap();
    let g = call.g.clone();
    assert_eq!(call.read(2, 2), v);
    assert_eq!(call.g, g);
    let h = call.h.clone();
    let rho = call.read(0, 0);
    check_compressibility_identity(call.read(8, 0), rho);
    assert_eq!(call.read(2, 2), v);
    assert_eq!(call.h, h);
}
