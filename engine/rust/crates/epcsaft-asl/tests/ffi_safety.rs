use epcsaft_asl::ffi::{AmplExports, Arglist, Callback, funcadd_ASL};
use std::{
    cell::Cell,
    ffi::{CStr, c_char, c_int, c_void},
    ptr::null_mut,
};

thread_local! {
    static PROPERTY: Cell<Option<Callback>> = const { Cell::new(None) };
}

#[allow(unsafe_code)]
extern "C" fn record(
    name: *const c_char,
    f: Callback,
    _: c_int,
    _: c_int,
    _: *mut c_void,
    _: *mut AmplExports,
) {
    // SAFETY: Registration passes a static terminated function name.
    if unsafe { CStr::from_ptr(name) } == c"epcsaft_pressure_property" {
        PROPERTY.set(Some(f))
    }
}

#[allow(unsafe_code)]
#[test]
fn malformed_requests_and_error_prefixes() {
    let mut host = AmplExports {
        Addfunc: Some(record),
        ..Default::default()
    };
    let mut map = [0, 1, 2, -1, -2, -3];
    let mut q = [300., 1e5, 1.];
    let mut strings = [c"bad".as_ptr(), c"0".as_ptr(), c"0".as_ptr()];
    let mut gradient = [9.; 3];
    let mut hes = [9.; 6];
    let mut args = Arglist {
        n: 6,
        nr: 3,
        at: map.as_mut_ptr(),
        ra: q.as_mut_ptr(),
        sa: strings.as_mut_ptr(),
        ..Default::default()
    };
    // SAFETY: All referenced buffers live throughout. The out-of-range count
    // must be rejected before any buffer access. Read errors immediately.
    unsafe {
        funcadd_ASL(null_mut());
        funcadd_ASL(&mut host);
        let f = PROPERTY.take().unwrap();
        assert!(f(null_mut()).is_nan());
        for prefix in ["", "'", "\""] {
            if prefix == "'" {
                args.derivs = gradient.as_mut_ptr()
            }
            if prefix == "\"" {
                args.hes = hes.as_mut_ptr()
            }
            assert!(f(&mut args).is_nan());
            assert!(
                CStr::from_ptr(args.Errmsg)
                    .to_str()
                    .unwrap()
                    .starts_with(&format!("{prefix}epcsaft_property:invalid_input:"))
            );
        }
        assert!(gradient.iter().chain(&hes).all(|v| v.is_nan()));
        map[5] = -2;
        assert!(f(&mut args).is_nan());
        assert!(
            CStr::from_ptr(args.Errmsg)
                .to_str()
                .unwrap()
                .contains("argument map")
        );
        map[5] = -3;
        args.at = map.as_mut_ptr();
        let oversized = vec![b'x'; 4 * 1024 * 1024 + 1];
        strings[0] = oversized.as_ptr().cast();
        args.sa = strings.as_mut_ptr();
        assert!(f(&mut args).is_nan());
        assert!(
            CStr::from_ptr(args.Errmsg)
                .to_str()
                .unwrap()
                .contains("4 MiB")
        );
        args.nr = 131;
        args.n = 134;
        gradient.fill(9.);
        assert!(f(&mut args).is_nan());
        assert_eq!(gradient, [9.; 3]);
    }
}
