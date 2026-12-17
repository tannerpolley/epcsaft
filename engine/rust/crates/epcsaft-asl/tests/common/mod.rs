use epcsaft_asl::ffi::{AmplExports, Arglist, Callback, funcadd_ASL};
use std::{
    cell::RefCell,
    ffi::{CStr, CString, c_char, c_int, c_void},
    ptr::null_mut,
};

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

pub struct Call {
    pub record: CString,
    pub q: Vec<f64>,
    pub fixed: Vec<c_char>,
    pub phase: usize,
    pub g: Vec<f64>,
    pub h: Vec<f64>,
}
impl Call {
    pub fn new(record: String, q: Vec<f64>, phase: usize) -> Self {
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
    pub fn call(&mut self, kind: usize, row: usize, order: usize) -> Result<f64, String> {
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
            n: nr
                + match kind {
                    0 | 6 | 12 | 18..=21 => 3,
                    1 | 7 | 13 => 1,
                    _ => 2,
                },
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
}
