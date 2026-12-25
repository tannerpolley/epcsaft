#![forbid(unsafe_code)]
//! Separate process-lifetime registries serialize admission and evaluation per family.
use crate::{
    Request, Row,
    equilibrium::Equilibrium,
    ffi::{self, Callback},
    ionic::Ionic,
    phase_margin::Margin,
    pressure::Property,
    saturation::Saturation,
};
use std::{
    collections::HashMap,
    ffi::{CStr, c_int},
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    sync::{Mutex, OnceLock},
};

pub(crate) struct Registration {
    pub name: &'static CStr,
    pub callback: Callback,
    pub nargs: c_int,
}

#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Family {
    Amount,
    SystemH,
    Solid,
    PhaseH,
    SolidH,
    Index,
    TitrantAmount,
    ConditionValue,
    PhasePressure,
    PhaseVolume,
    ConfinedCharge,
    PotentialDifference,

    Property,
    Caloric,
    Saturation,
    Ionic,
    PhaseMargin,
}
impl Family {
    pub fn strings(self) -> c_int {
        match self {
            Self::Amount | Self::Property | Self::Caloric => 3,
            Self::SystemH => 1,
            _ => 2,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::Property | Self::Caloric => "property",
            Self::PhaseMargin => "phase_margin",
            Self::Ionic => "ionic_reference",
            Self::Saturation => "pure_saturation",
            _ => "equilibrium",
        }
    }
}
pub(crate) const FUNCTIONS: &[Registration] = &[
    Registration {
        name: c"epcsaft_equilibrium_phase_component_amount",
        callback: ffi::Amount::<2>,
        nargs: -5,
    },
    Registration {
        name: c"epcsaft_equilibrium_system_enthalpy",
        callback: ffi::SystemH::<2>,
        nargs: -3,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_amount",
        callback: ffi::Solid::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_enthalpy",
        callback: ffi::PhaseH::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_enthalpy",
        callback: ffi::SolidH::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_saturation_index",
        callback: ffi::Index::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_component_amount_first_order",
        callback: ffi::Amount::<1>,
        nargs: -5,
    },
    Registration {
        name: c"epcsaft_equilibrium_system_enthalpy_first_order",
        callback: ffi::SystemH::<1>,
        nargs: -3,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_amount_first_order",
        callback: ffi::Solid::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_enthalpy_first_order",
        callback: ffi::PhaseH::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_enthalpy_first_order",
        callback: ffi::SolidH::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_saturation_index_first_order",
        callback: ffi::Index::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_component_amount_value",
        callback: ffi::Amount::<0>,
        nargs: -5,
    },
    Registration {
        name: c"epcsaft_equilibrium_system_enthalpy_value",
        callback: ffi::SystemH::<0>,
        nargs: -3,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_amount_value",
        callback: ffi::Solid::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_enthalpy_value",
        callback: ffi::PhaseH::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_enthalpy_value",
        callback: ffi::SolidH::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_solid_saturation_index_value",
        callback: ffi::Index::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_pressure_property",
        callback: ffi::Property::<2>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_property_first_order",
        callback: ffi::Property::<1>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_caloric",
        callback: ffi::Caloric::<2>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_caloric_first_order",
        callback: ffi::Caloric::<1>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pure_saturation",
        callback: ffi::Saturation::<2>,
        nargs: -3,
    },
    Registration {
        name: c"epcsaft_pure_saturation_first_order",
        callback: ffi::Saturation::<1>,
        nargs: -3,
    },
    Registration {
        name: c"epcsaft_ionic_reference",
        callback: ffi::Ionic::<2>,
        nargs: 4,
    },
    Registration {
        name: c"epcsaft_equilibrium_titrant_amount",
        callback: ffi::TitrantAmount::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_condition_value",
        callback: ffi::ConditionValue::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_pressure",
        callback: ffi::PhasePressure::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_volume",
        callback: ffi::PhaseVolume::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_confined_charge",
        callback: ffi::ConfinedCharge::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_potential_difference",
        callback: ffi::PotentialDifference::<2>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_titrant_amount_first_order",
        callback: ffi::TitrantAmount::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_condition_value_first_order",
        callback: ffi::ConditionValue::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_pressure_first_order",
        callback: ffi::PhasePressure::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_volume_first_order",
        callback: ffi::PhaseVolume::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_confined_charge_first_order",
        callback: ffi::ConfinedCharge::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_potential_difference_first_order",
        callback: ffi::PotentialDifference::<1>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_titrant_amount_value",
        callback: ffi::TitrantAmount::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_condition_value_value",
        callback: ffi::ConditionValue::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_pressure_value",
        callback: ffi::PhasePressure::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_phase_volume_value",
        callback: ffi::PhaseVolume::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_confined_charge_value",
        callback: ffi::ConfinedCharge::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_equilibrium_potential_difference_value",
        callback: ffi::PotentialDifference::<0>,
        nargs: -4,
    },
    Registration {
        name: c"epcsaft_phase_margin",
        callback: ffi::PhaseMargin::<2>,
        nargs: -6,
    },
    Registration {
        name: c"epcsaft_phase_margin_first_order",
        callback: ffi::PhaseMargin::<1>,
        nargs: -6,
    },
];
static EQUILIBRIUM: Registry<Equilibrium> = OnceLock::new();
static SATURATION: Registry<Saturation> = OnceLock::new();

type Registry<T> = OnceLock<Mutex<HashMap<Vec<u8>, T>>>;
static PROPERTY: Registry<Property> = OnceLock::new();
static MARGIN: Registry<Margin> = OnceLock::new();
static IONIC: Registry<Ionic> = OnceLock::new();

fn prepared<T>(
    records: &Registry<T>,
    kind: &str,
    record: &str,
    build: impl FnOnce(&str) -> Result<T, String>,
    run: impl FnOnce(&mut T) -> Result<Row, String>,
) -> Result<Row, String> {
    let mut map = records
        .get_or_init(Default::default)
        .lock()
        .unwrap_or_else(|e| e.into_inner());
    let key = record.as_bytes();
    if !map.contains_key(key) {
        let context = build(record)?;
        map.insert(key.to_vec(), context);
        eprintln!("epcsaft_{kind} prepared record {}", map.len());
    }
    match catch_unwind(AssertUnwindSafe(|| run(map.get_mut(key).unwrap()))) {
        Ok(result) => result,
        Err(payload) => {
            map.remove(key);
            drop(map);
            resume_unwind(payload)
        }
    }
}

pub(crate) fn evaluate(
    request: &Request<'_>,
    family: Family,
    value_only: bool,
) -> Result<Row, String> {
    match family {
        Family::Saturation => prepared(
            &SATURATION,
            family.name(),
            request.record,
            Saturation::prepare,
            |s| s.evaluate(request),
        ),
        Family::PhaseMargin => prepared(
            &MARGIN,
            family.name(),
            request.record,
            |raw| Margin::prepare(raw, request.selector),
            |context| context.evaluate(request),
        ),
        Family::Ionic => prepared(
            &IONIC,
            "ionic_reference",
            request.record,
            Ionic::prepare,
            |context| context.evaluate(request),
        ),
        Family::Property | Family::Caloric => prepared(
            &PROPERTY,
            "property",
            request.record,
            Property::prepare,
            |context| context.evaluate(request, family == Family::Caloric),
        ),
        _ => {
            let o = crate::equilibrium::observable(request, family);
            prepared(
                &EQUILIBRIUM,
                family.name(),
                request.record,
                |raw| Equilibrium::prepare(raw, o),
                |s| s.evaluate(request, o, value_only),
            )
            .map_err(|e| {
                if e.starts_with("epcsaft_equilibrium:") {
                    e
                } else {
                    format!(
                        "epcsaft_equilibrium:untyped:{}: {e}",
                        epcsaft_eq::solved_state_observable_id(&o)
                    )
                }
            })
        }
    }
}

#[test]
fn panic_discards_only_the_affected_record() {
    let records: Registry<usize> = OnceLock::new();
    let build = |_: &str| Ok(0);
    let visit = |n: &mut usize| {
        *n += 1;
        Ok(Row {
            value: *n as f64,
            ..Default::default()
        })
    };
    let read = |key: &str| prepared(&records, "test", key, build, visit).unwrap().value;
    assert_eq!(read("a"), 1.);
    assert_eq!(read("b"), 1.);
    let panic = catch_unwind(|| {
        prepared(&records, "test", "a", build, |n| {
            *n = 100;
            panic!("probe")
        })
    });
    assert!(panic.is_err());
    assert_eq!(read("a"), 1.);
    assert_eq!(read("b"), 2.);
}
