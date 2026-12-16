//! Separate process-lifetime registries serialize admission and evaluation per family.
use crate::{
    Request, Row,
    ffi::{Callback, callback},
    ionic::Ionic,
    pressure::Property,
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

pub(crate) const FUNCTIONS: &[Registration] = &[
    Registration {
        name: c"epcsaft_pressure_property",
        callback: callback::<false, false, false>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_property_first_order",
        callback: callback::<false, false, true>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_caloric",
        callback: callback::<false, true, false>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_pressure_caloric_first_order",
        callback: callback::<false, true, true>,
        nargs: -7,
    },
    Registration {
        name: c"epcsaft_ionic_reference",
        callback: callback::<true, false, false>,
        nargs: 4,
    },
];

type Registry<T> = OnceLock<Mutex<HashMap<Vec<u8>, T>>>;
static PROPERTY: Registry<Property> = OnceLock::new();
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

pub(crate) fn evaluate(request: &Request<'_>, ionic: bool, caloric: bool) -> Result<Row, String> {
    if ionic {
        prepared(
            &IONIC,
            "ionic_reference",
            request.record,
            Ionic::prepare,
            |context| context.evaluate(request),
        )
    } else {
        prepared(
            &PROPERTY,
            "property",
            request.record,
            Property::prepare,
            |context| context.evaluate(request, caloric),
        )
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
