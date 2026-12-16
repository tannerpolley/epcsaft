//! ASL real-valued callbacks accepting symbolic arguments.
use crate::ffi::Callback;
use std::ffi::{CStr, c_int};

pub struct Registration {
    pub name: &'static CStr,
    pub callback: Callback,
    /// ASL encodes a minimum of n arguments as -(n + 1).
    pub nargs: c_int,
}

pub(crate) const FUNCTIONS: &[Registration] = &[];

pub(crate) fn register(entries: &[Registration], mut add: impl FnMut(&Registration, c_int)) {
    const FUNCADD_REAL_VALUED: c_int = 0;
    const FUNCADD_STRING_ARGS: c_int = 1;
    for entry in entries {
        add(entry, FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS);
    }
}
