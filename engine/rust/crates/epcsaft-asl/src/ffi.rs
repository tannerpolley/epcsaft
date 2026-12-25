//! Layouts follow epcsaft-asl/include/funcadd.h.
#![allow(unsafe_code, non_snake_case)]
#![deny(unsafe_op_in_unsafe_fn)]

use crate::registry::Family;
use crate::{Request, Row, packed, registry};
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

const MAX_REAL: usize = 130;
const MAX_BYTES: usize = 4 * 1024 * 1024;

/// # Safety
/// A nonnull pointer must be readable up to its NUL terminator or the record limit plus one.
unsafe fn text<'a>(ptr: *const c_char) -> Result<&'a str, String> {
    if ptr.is_null() {
        return Err("missing string argument".into());
    }
    for len in 0..=MAX_BYTES {
        // SAFETY: Only inspect the next byte while within the bounded string.
        if unsafe { *ptr.add(len) } == 0 {
            // SAFETY: These bytes were just read and the host retains them for the call.
            let bytes = unsafe { std::slice::from_raw_parts(ptr.cast(), len) };
            return std::str::from_utf8(bytes).map_err(|_| "invalid UTF-8".into());
        }
    }
    Err("equilibrium record exceeds 4 MiB".into())
}

fn selector(s: &str) -> Result<usize, String> {
    if s.bytes().all(|v| v.is_ascii_digit())
        && let Ok(i) = s.parse()
    {
        return Ok(i);
    }
    Err("invalid observable selector".into())
}

// SAFETY contract of callback applies to all output storage.
unsafe fn write(args: &Arglist, live: &[bool], row: Option<&Row>) {
    for (j, &used) in live.iter().enumerate() {
        if !used {
            continue;
        }
        if !args.derivs.is_null() {
            let v = row
                .and_then(|r| r.gradient.get(j))
                .copied()
                .unwrap_or(f64::NAN);
            // SAFETY: j is below the validated real count.
            unsafe { args.derivs.add(j).write(v) }
        }
        if !args.hes.is_null() {
            for (i, &used) in live[..=j].iter().enumerate() {
                if used {
                    let k = packed(i, j);
                    let v = row
                        .and_then(|r| r.hessian.get(k))
                        .copied()
                        .unwrap_or(f64::NAN);
                    // SAFETY: i <= j < nr bounds this packed Hessian index.
                    unsafe { args.hes.add(k).write(v) }
                }
            }
        }
    }
}

// Bind the family at registration without relying on the host to retain funcinfo.
macro_rules! callbacks {
    ($($family:ident),*) => {$(
        /// # Safety
        /// A non-null argument list must be exclusive, with initialized inputs of
        /// the declared lengths, bounded C strings and disjoint writable outputs.
        pub(crate) unsafe extern "C" fn $family<const MAXIMUM:usize>(ptr:*mut Arglist)->f64{
            // SAFETY: The host grants exclusive access for this invocation.
            let Some(args)=(unsafe {ptr.as_mut()}) else{return f64::NAN};
            // SAFETY: Forward the host's buffer contract unchanged.
            unsafe {evaluate(args,Family::$family,MAXIMUM,|request|
                registry::evaluate(request,Family::$family,MAXIMUM==0))}
        }
    )*};
}
callbacks!(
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
    PhaseMargin
);

unsafe fn evaluate(
    args: &mut Arglist,
    family: Family,
    maximum: usize,
    run: impl FnOnce(&Request<'_>) -> Result<Row, String>,
) -> f64 {
    args.Errmsg = null_mut();
    let mut mask = [false; MAX_REAL];
    let mut validated = 0;
    let result = contain(|| {
        let call = || -> Result<Row, String> {
            let strings = family.strings();
            let ionic = family == Family::Ionic;
            let arity = match family {
                Family::Property | Family::Caloric => {
                    "property callback requires real arguments and three strings"
                }
                Family::PhaseMargin => {
                    "phase margin requires T, P, weights, parameters, record and selector"
                }
                Family::Ionic => "ionic reference callback requires T, P, record and ion selector",
                Family::Saturation => "expected a fixed intensive, parameters, record and mode",
                _ => "equilibrium callback requires real q and the record",
            };
            if !(1..=MAX_REAL as c_int).contains(&args.nr) {
                return Err(arity.into());
            }
            let nr = args.nr as usize;
            for (i, used) in mask[..nr].iter_mut().enumerate() {
                // SAFETY: The host supplies nr dig entries when non-null.
                *used = args.dig.is_null() || unsafe { *args.dig.add(i) == 0 };
            }
            validated = nr;
            if maximum != 0 {
                // SAFETY: mask is initialized for all validated real slots.
                unsafe { write(args, &mask[..nr], None) };
            }
            if args.n != args.nr + strings
                || args.at.is_null()
                || args.ra.is_null()
                || args.sa.is_null()
            {
                return Err(arity.into());
            }
            for i in 0..args.n {
                // SAFETY: The host supplies n map entries and n was validated.
                if unsafe { *args.at.add(i as usize) }
                    != if i < args.nr { i } else { args.nr - 1 - i }
                {
                    return Err("invalid argument map".into());
                }
            }
            // SAFETY: nr and the string count are validated. All input storage
            // remains readable for the duration of run.
            let (q, record, row, phase) = unsafe {
                (
                    std::slice::from_raw_parts(args.ra, nr),
                    text(*args.sa)?,
                    if strings >= 2 {
                        selector(text(*args.sa.add(1))?)?
                    } else {
                        0
                    },
                    if strings < 3 {
                        0
                    } else {
                        selector(text(*args.sa.add(2))?)?
                    },
                )
            };
            if (matches!(family, Family::Property | Family::Caloric) && phase > 1)
                || family == Family::Amount && (row >= 2 || phase >= 64)
                || matches!(
                    family,
                    Family::Solid
                        | Family::SolidH
                        | Family::PhaseH
                        | Family::Index
                        | Family::TitrantAmount
                        | Family::ConditionValue
                        | Family::PhasePressure
                        | Family::PhaseVolume
                        | Family::ConfinedCharge
                        | Family::PotentialDifference
                ) && row >= 64
                || ionic && row > 1
                || family == Family::Saturation && row > 2
            {
                return Err("invalid observable selector".into());
            }
            if ionic && nr != 2 {
                return Err("ionic reference requires exactly two real arguments".into());
            }
            if matches!(family, Family::Ionic | Family::Saturation)
                && (q.iter().any(|x| !x.is_finite())
                    || q.iter()
                        .take(if family == Family::Saturation { 1 } else { 2 })
                        .any(|&x| x <= 0.))
            {
                return Err("T and P must be finite and positive, other coordinates finite".into());
            }
            let order = if (maximum == 2 || family == Family::Saturation && row == 1)
                && !args.hes.is_null()
            {
                2
            } else {
                usize::from(maximum != 0 && !args.derivs.is_null())
            };
            run(&Request {
                record,
                q,
                live: &mask[..nr],
                selector: row,
                phase,
                order,
                gradient: !args.derivs.is_null(),
            })
        };
        match call() {
            Ok(row) => {
                if maximum != 0 {
                    // SAFETY: Only validated slots with live endpoints are written.
                    unsafe { write(args, &mask[..validated], Some(&row)) };
                }
                Some(row.value)
            }
            Err(reason) => {
                let kind = family.name();
                let message = if reason.starts_with("epcsaft_") {
                    reason
                } else if kind == "equilibrium" {
                    format!("epcsaft_equilibrium:untyped:request: {reason}")
                } else if family == Family::Ionic {
                    format!("epcsaft_{kind}:{reason}")
                } else {
                    format!("epcsaft_{kind}:invalid_input:{reason}")
                };
                let prefix = if maximum != 0 && !args.hes.is_null() {
                    "\""
                } else if maximum != 0 && !args.derivs.is_null() {
                    "'"
                } else {
                    ""
                };
                // SAFETY: validated is zero until the real buffer is checked.
                let controls = if validated == 0 || args.ra.is_null() {
                    &[][..]
                } else {
                    // SAFETY: The host guarantees nr real values for this call.
                    unsafe { std::slice::from_raw_parts(args.ra, validated) }
                };

                eprintln!("epcsaft_{kind} failure: {message} controls={controls:?}");
                let text = CString::new(format!("{prefix}{message}")).ok()?;
                args.Errmsg = ERROR.with(|slot| {
                    *slot.borrow_mut() = text;
                    slot.borrow().as_ptr().cast_mut()
                });
                None
            }
        }
    });
    if let Some(Some(value)) = result {
        return value;
    }
    // SAFETY: validated is zero until all live slots have been determined.
    unsafe { write(args, &mask[..validated], None) };
    if args.Errmsg.is_null() {
        let fallback = if maximum != 0 && !args.hes.is_null() {
            c"\"ASL callback failed"
        } else if maximum != 0 && !args.derivs.is_null() {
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
#[unsafe(no_mangle)]
pub unsafe extern "C" fn funcadd_ASL(ae: *mut AmplExports) {
    contain(|| {
        if ae.is_null() {
            return;
        }
        // SAFETY: Read only the required prefix, even for older ASL hosts.
        if let Some(add) = unsafe { (*ae).Addfunc } {
            for entry in registry::FUNCTIONS {
                // SAFETY: The host owns ae and the name and callback are static.
                unsafe {
                    add(
                        entry.name.as_ptr(),
                        entry.callback,
                        1,
                        entry.nargs,
                        null_mut(),
                        ae,
                    )
                }
            }
        }
    });
}

#[test]
fn panic_and_unformattable_errors_invalidate_only_live_entries() {
    let mut map = [0, 1, -1, -2];
    let mut q = [300., 1e5];
    let mut strings = [c"record".as_ptr(), c"0".as_ptr()];
    let mut gradient = [9.; 2];
    let mut hessian = [9.; 3];
    let mut dig = [0, 1];
    let mut args = Arglist {
        n: 4,
        nr: 2,
        at: map.as_mut_ptr(),
        ra: q.as_mut_ptr(),
        sa: strings.as_mut_ptr(),
        derivs: gradient.as_mut_ptr(),
        hes: hessian.as_mut_ptr(),
        dig: dig.as_mut_ptr(),
        ..Default::default()
    };
    for panic in [true, false] {
        gradient.fill(9.);
        hessian.fill(9.);
        // SAFETY: The arrays above have the declared widths and outlive the call.
        unsafe {
            assert!(
                evaluate(&mut args, Family::Ionic, 2, |_| {
                    if panic {
                        panic!("test panic")
                    }
                    Err("bad\0error".into())
                })
                .is_nan()
            );
            assert_eq!(
                std::ffi::CStr::from_ptr(args.Errmsg),
                c"\"ASL callback failed"
            );
        }
        assert!(gradient[0].is_nan() && hessian[0].is_nan());
        assert_eq!(gradient[1], 9.);
        assert_eq!(hessian[1..], [9., 9.]);
    }
}

#[test]
fn thread_local_error_survives_success_and_other_threads() {
    let mut map = [0, 1, -1, -2];
    let mut q = [300., 1e5];
    let mut strings = [c"record".as_ptr(), c"0".as_ptr()];
    let mut args = Arglist {
        n: 4,
        nr: 2,
        at: map.as_mut_ptr(),
        ra: q.as_mut_ptr(),
        sa: strings.as_mut_ptr(),
        ..Default::default()
    };
    // SAFETY: All inputs have their declared widths and remain alive. No derivative buffers.
    unsafe {
        assert!(evaluate(&mut args, Family::Ionic, 2, |_| Err("original".into())).is_nan());
        let saved = args.Errmsg;
        std::thread::spawn(|| {
            ERROR.with(|slot| *slot.borrow_mut() = CString::new("other thread").unwrap());
        })
        .join()
        .unwrap();
        assert_eq!(
            evaluate(&mut args, Family::Ionic, 2, |_| Ok(Row::default())),
            0.
        );
        assert!(args.Errmsg.is_null());
        assert_eq!(
            std::ffi::CStr::from_ptr(saved),
            c"epcsaft_ionic_reference:original"
        );
    }
}
