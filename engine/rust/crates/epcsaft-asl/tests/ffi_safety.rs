use epcsaft_asl::ffi::{
    AmplExports, Arglist, Callback, Evaluation, callback, funcadd_ASL, install,
};
use epcsaft_asl::registry::Registration;
use std::cell::Cell;
use std::ffi::{CStr, c_char, c_int, c_void};
use std::ptr::null_mut;

struct Probe;
impl Evaluation for Probe {
    fn run(args: &mut Arglist) -> Result<f64, String> {
        match args.n {
            0 => panic!("probe"),
            1 => Err("invalid input".into()),
            _ => Ok(42.0),
        }
    }
}

#[test]
#[allow(unsafe_code)]
fn evaluation_boundary() {
    let mut args = Arglist::default();
    let mut derivative = 0.0;
    // SAFETY: Null is explicitly accepted. All other calls borrow a live list,
    // and each message is read before the next callback replaces it.
    unsafe {
        assert!(callback::<Probe>(null_mut()).is_nan());
        assert!(callback::<Probe>(&mut args).is_nan());
        assert_eq!(CStr::from_ptr(args.Errmsg), c"ASL callback failed");
        args.n = 1;
        args.derivs = &mut derivative;
        assert!(callback::<Probe>(&mut args).is_nan());
        assert_eq!(CStr::from_ptr(args.Errmsg), c"'invalid input");
        args.hes = &mut derivative;
        assert!(callback::<Probe>(&mut args).is_nan());
        assert_eq!(CStr::from_ptr(args.Errmsg), c"\"invalid input");
        args.n = 2;
        assert_eq!(callback::<Probe>(&mut args), 42.0);
        assert!(args.Errmsg.is_null());
    }
}

type Received = (
    *const c_char,
    Callback,
    c_int,
    c_int,
    *mut c_void,
    *mut AmplExports,
);
thread_local! {
    static RECEIVED: Cell<Option<Received>> = const { Cell::new(None) };
}

extern "C" fn record(
    name: *const c_char,
    f: Callback,
    flags: c_int,
    nargs: c_int,
    info: *mut c_void,
    host: *mut AmplExports,
) {
    RECEIVED.set(Some((name, f, flags, nargs, info, host)));
}

#[test]
#[allow(unsafe_code)]
fn registration_contract() {
    let mut host = AmplExports::default();
    let entry = Registration {
        name: c"probe",
        callback: callback::<Probe>,
        nargs: -7,
    };
    // SAFETY: The mock table and its Addfunc function remain live throughout.
    unsafe {
        funcadd_ASL(null_mut());
        install(&mut host, std::slice::from_ref(&entry));
        host.Addfunc = Some(record);
        funcadd_ASL(&mut host);
        assert!(RECEIVED.get().is_none());
        install(&mut host, std::slice::from_ref(&entry));
    }
    let (name, f, flags, nargs, info, ae) = RECEIVED.take().unwrap();
    assert_eq!(name, entry.name.as_ptr());
    assert!(std::ptr::fn_addr_eq(f, entry.callback));
    assert_eq!((flags, nargs), (1, -7));
    assert!(info.is_null());
    assert_eq!(ae, &raw mut host);
}
