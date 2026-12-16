//! Layouts follow build/subprojects/packagefiles/asl/funcadd.h.
#![allow(non_snake_case)]

use crate::registry::{self, Registration};
use std::cell::RefCell;
use std::ffi::{CString, c_char, c_int, c_long, c_void};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::ptr::null_mut;

pub type Callback = unsafe extern "C" fn(*mut Arglist) -> f64;
type AddFunc =
    unsafe extern "C" fn(*const c_char, Callback, c_int, c_int, *mut c_void, *mut AmplExports);
// Unused host callbacks are opaque function pointers, never invoked.
type Slot = Option<unsafe extern "C" fn()>;

#[repr(C)]
#[derive(Default)]
pub struct AmplExports {
    pub StdErr: *mut c_void,
    pub Addfunc: Option<AddFunc>,
    pub ASLdate: c_long,
    pub FprintF: Slot,
    pub PrintF: Slot,
    pub SprintF: Slot,
    pub VfprintF: Slot,
    pub VsprintF: Slot,
    pub Strtod: Slot,
    pub Crypto: Slot,
    pub asl: *mut c_void,
    pub AtExit: Slot,
    pub AtReset: Slot,
    pub Tempmem: Slot,
    pub Add_table_handler: Slot,
    pub Private: *mut c_void,
    pub Qsortv: Slot,
    pub StdIn: *mut c_void,
    pub StdOut: *mut c_void,
    pub Clearerr: Slot,
    pub Fclose: Slot,
    pub Fdopen: Slot,
    pub Feof: Slot,
    pub Ferror: Slot,
    pub Fflush: Slot,
    pub Fgetc: Slot,
    pub Fgets: Slot,
    pub Fileno: Slot,
    pub Fopen: Slot,
    pub Fputc: Slot,
    pub Fputs: Slot,
    pub Fread: Slot,
    pub Freopen: Slot,
    pub Fscanf: Slot,
    pub Fseek: Slot,
    pub Ftell: Slot,
    pub Fwrite: Slot,
    pub Pclose: Slot,
    pub Perror: Slot,
    pub Popen: Slot,
    pub Puts: Slot,
    pub Rewind: Slot,
    pub Scanf: Slot,
    pub Setbuf: Slot,
    pub Setvbuf: Slot,
    pub Sscanf: Slot,
    pub Tempnam: Slot,
    pub Tmpfile: Slot,
    pub Tmpnam: Slot,
    pub Ungetc: Slot,
    pub AI: *mut c_void,
    pub Getenv: Slot,
    pub Breakfunc: Slot,
    pub Breakarg: *mut c_void,
    pub SnprintF: Slot,
    pub VsnprintF: Slot,
    pub Addrand: Slot,
    pub Addrandinit: Slot,
}

#[repr(C)]
#[derive(Default)]
pub struct Arglist {
    pub n: c_int,
    pub nr: c_int,
    pub at: *mut c_int,
    pub ra: *mut f64,
    pub sa: *mut *const c_char,
    pub derivs: *mut f64,
    pub hes: *mut f64,
    pub dig: *mut c_char,
    pub funcinfo: *mut c_void,
    pub AE: *mut AmplExports,
    pub f: *mut c_void,
    pub tva: *mut c_void,
    pub Errmsg: *mut c_char,
    pub TMI: *mut c_void,
    pub Private: *mut c_void,
    pub nin: c_int,
    pub nout: c_int,
    pub nsin: c_int,
    pub nsout: c_int,
}

// A panic payload can itself panic in Drop. Never unwind through the host.
fn contain<T>(run: impl FnOnce() -> T) -> Option<T> {
    catch_unwind(AssertUnwindSafe(run))
        .map_err(std::mem::forget)
        .ok()
}

thread_local! {
    static ERROR: RefCell<CString> = RefCell::default();
}

pub trait Evaluation {
    fn run(args: &mut Arglist) -> Result<f64, String>;
}

/// The host may read Errmsg until the next evaluation on this thread.
///
/// # Safety
/// A non-null pointer must identify an exclusive, initialized ASL argument list.
#[allow(unsafe_code)]
pub unsafe extern "C" fn callback<E: Evaluation>(args: *mut Arglist) -> f64 {
    // SAFETY: The caller grants exclusive access for this invocation.
    let Some(args) = (unsafe { args.as_mut() }) else {
        return f64::NAN;
    };
    evaluate(args, E::run)
}

fn evaluate(args: &mut Arglist, run: impl FnOnce(&mut Arglist) -> Result<f64, String>) -> f64 {
    args.Errmsg = null_mut();
    let result = contain(|| match run(args) {
        Ok(value) => Some(value),
        Err(mut message) => {
            if !args.hes.is_null() {
                message.insert(0, '"');
            } else if !args.derivs.is_null() {
                message.insert(0, '\'');
            }
            let text = CString::new(message).ok()?;
            args.Errmsg = ERROR.with(|slot| {
                *slot.borrow_mut() = text;
                slot.borrow().as_ptr().cast_mut()
            });
            None
        }
    });
    if let Some(Some(value)) = result {
        return value;
    }
    if args.Errmsg.is_null() {
        let fallback = if !args.hes.is_null() {
            c"\"ASL callback failed"
        } else if !args.derivs.is_null() {
            c"'ASL callback failed"
        } else {
            c"ASL callback failed"
        };
        args.Errmsg = fallback.as_ptr().cast_mut();
    }
    f64::NAN
}

/// # Safety
/// A non-null host must provide a readable Addfunc slot and, when present,
/// a valid registration function accepting the original host pointer.
#[allow(unsafe_code)]
pub unsafe fn install(ae: *mut AmplExports, entries: &[Registration]) {
    if ae.is_null() {
        return;
    }
    // SAFETY: Read only the required prefix, even for older ASL hosts.
    if let Some(add) = unsafe { (*ae).Addfunc } {
        registry::register(entries, |entry, flags| {
            // SAFETY: The host owns ae and the name and callback are static.
            unsafe {
                add(
                    entry.name.as_ptr(),
                    entry.callback,
                    flags,
                    entry.nargs,
                    null_mut(),
                    ae,
                )
            }
        });
    }
}

/// # Safety
/// The host must satisfy the contract of [install].
#[allow(unsafe_code)]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn funcadd_ASL(ae: *mut AmplExports) {
    // SAFETY: The entry point forwards the host pointer unchanged.
    contain(|| unsafe { install(ae, registry::FUNCTIONS) });
}
