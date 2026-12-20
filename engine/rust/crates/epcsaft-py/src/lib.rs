//! Python declarations and views of native Engine results.
#![forbid(unsafe_code)]
#![cfg(feature = "extension-module")]
#![allow(clippy::too_many_arguments)] // Python call signatures follow the public stub.

use epcsaft_props as props;
use pyo3::sync::PyOnceLock;
use pyo3::{
    IntoPyObjectExt,
    prelude::*,
    types::{PyDict, PyList},
};
use std::{collections::HashMap, sync::Arc};

type Object = Py<PyAny>;
type Output = PyResult<Object>;

/// Nested field conversion is lazy. Only the requested column crosses the boundary.
trait View {
    fn view(&self, py: Python<'_>) -> Output;
}
macro_rules! scalar {
    ($($t:ty),*) => {$(impl View for $t {
        fn view(&self, py: Python<'_>) -> Output { self.into_py_any(py) }
    })*};
}
scalar!(usize, i32, i8, u32, f64, bool, String, &str);
impl<T: View> View for Option<T> {
    fn view(&self, py: Python<'_>) -> Output {
        self.as_ref().map_or_else(|| Ok(py.None()), |v| v.view(py))
    }
}
impl<T: View> View for Arc<T> {
    fn view(&self, py: Python<'_>) -> Output {
        self.as_ref().view(py)
    }
}
impl<T: View> View for Vec<T> {
    fn view(&self, py: Python<'_>) -> Output {
        self.as_slice().view(py)
    }
}
impl<T: View> View for [T] {
    fn view(&self, py: Python<'_>) -> Output {
        let list = PyList::empty(py);
        for v in self {
            list.append(v.view(py)?)?;
        }
        Ok(list.into_any().unbind())
    }
}
impl<T: View, const N: usize> View for [T; N] {
    fn view(&self, py: Python<'_>) -> Output {
        self.as_slice().view(py)
    }
}
impl<A: View, B: View> View for (A, B) {
    fn view(&self, py: Python<'_>) -> Output {
        (self.0.view(py)?, self.1.view(py)?).into_py_any(py)
    }
}

macro_rules! cached_modules {
    ($($function:ident => $name:literal),+ $(,)?) => {$(
        fn $function(py: Python<'_>) -> PyResult<&Bound<'_, PyModule>> {
            static MODULE: PyOnceLock<Py<PyModule>> = PyOnceLock::new();
            Ok(MODULE.get_or_try_init(py, || py.import($name).map(Bound::unbind))?.bind(py))
        }
    )+};
}
cached_modules!(
    core_module => "epcsaft._core",
    parameters_module => "epcsaft.parameters",
    package_module => "epcsaft",
    numpy_module => "numpy",
    copy_module => "copy",
    dataclasses_module => "dataclasses",
    builtins_module => "builtins",
    enum_module => "enum",
);

// Run both files in _core's namespace so declarations see the registered
// native types and keep their public module identity. The package loader
// handles bytecode caching. Direct extension builds have no staged files.
fn declarations(m: &Bound<'_, PyModule>, name: &str, source: &str) -> PyResult<()> {
    use pyo3::types::{PyCode, PyCodeMethods};
    let spec = m
        .py()
        .import("importlib.util")?
        .call_method1("find_spec", (name,))?;
    if spec.is_none() {
        let source = std::ffi::CString::new(source).expect("binding declarations");
        return m.py().run(&source, Some(&m.dict()), None);
    }
    spec.getattr("loader")?
        .call_method1("get_code", (name,))?
        .cast::<PyCode>()?
        .run(Some(&m.dict()), None)?;
    Ok(())
}

struct EnumTable {
    class: Object,
    members: HashMap<String, Object>,
}

// Read the final public classes lazily: some native enums have gaps and
// are replaced during registration to preserve their Python ordinals.
fn enum_table(py: Python<'_>, class: &str) -> PyResult<&'static EnumTable> {
    static TABLES: PyOnceLock<HashMap<String, EnumTable>> = PyOnceLock::new();
    let tables = TABLES.get_or_try_init(py, || -> PyResult<_> {
        let meta = enum_module(py)?.getattr("EnumMeta")?;
        let mut tables = HashMap::new();
        for (key, value) in core_module(py)?.dict().iter() {
            if value.is_instance(&meta)? {
                let members = value
                    .getattr("__members__")?
                    .call_method0("copy")?
                    .extract()?;
                tables.insert(
                    key.extract()?,
                    EnumTable {
                        class: value.unbind(),
                        members,
                    },
                );
            }
        }
        Ok(tables)
    })?;
    tables
        .get(class)
        .ok_or_else(|| pyo3::exceptions::PyAttributeError::new_err(class.to_owned()))
}

fn member(py: Python<'_>, class: &str, name: &str) -> Output {
    enum_table(py, class)?
        .members
        .get(name)
        .map(|v| v.clone_ref(py))
        .ok_or_else(|| pyo3::exceptions::PyAttributeError::new_err(name.to_owned()))
}
fn enumeration(m: &Bound<'_, PyModule>, name: &str, names: &str) -> PyResult<()> {
    let py = m.py();
    let values = PyDict::new(py);
    for (i, k) in names.split_whitespace().enumerate() {
        values.set_item(k, if name == "Category" { i + 2 } else { i })?;
    }
    let cls = enum_module(py)?.getattr("Enum")?.call1((name, values))?;
    cls.setattr("__module__", "epcsaft._core")?;
    if name == "DensityBranch" {
        cls.setattr("__int__", py.eval(c"lambda self: self.value", None, None)?)?;
    }
    m.add(name, cls)
}
// The registration and projection share the same names even when the native
// discriminants differ from Python's values.
macro_rules! output_enum {
    ($register:ident, $t:ty, $name:literal, $($v:ident),+ $(,)?) => {
        fn $register(m: &Bound<'_, PyModule>) -> PyResult<()> {
            enumeration(m, $name, concat!($(stringify!($v), " ",)+))
        }
        impl View for $t {
            fn view(&self, py: Python<'_>) -> Output {
                member(py, $name, match self { $(Self::$v => stringify!($v),)+ })
            }
        }
    };
}

/// Convert by spelling, since internal discriminants need not match the ABI.
macro_rules! named {
    ($t:ty,$name:literal, $($v:ident),+) => {
        impl View for $t {
            fn view(&self,py:Python<'_>)->Output {
                #[allow(unreachable_patterns)] // Some enums expose only a public subset.
                match self {
                    $(Self::$v => member(py, $name, stringify!($v)),)+
                    _ => Err(pyo3::exceptions::PyAttributeError::new_err(format!("{self:?}"))),
                }
            }
        }
        impl NativeEnum for $t {
            fn parse(name:&str)->Option<Self> {
                match name { $(stringify!($v)=>Some(Self::$v),)+ _=>None }
            }
            const CLASS:&'static str=$name;
        }
    }
}
trait NativeEnum: Sized {
    const CLASS: &'static str;
    fn parse(name: &str) -> Option<Self>;
}
struct Arg<T>(T);
impl<'a, 'py, T: NativeEnum> FromPyObject<'a, 'py> for Arg<T> {
    type Error = PyErr;
    fn extract(v: Borrowed<'a, 'py, PyAny>) -> PyResult<Self> {
        if v.get_type()
            .is(enum_table(v.py(), T::CLASS)?.class.bind(v.py()))
            && let Some(a) = T::parse(v.getattr("name")?.extract::<&str>()?)
        {
            return Ok(Self(a));
        }
        Err(pyo3::exceptions::PyTypeError::new_err(format!(
            "expected {}",
            T::CLASS
        )))
    }
}
fn values<T>(v: Vec<Arg<T>>) -> Vec<T> {
    v.into_iter().map(|a| a.0).collect()
}

macro_rules! classes {
    ($m:ident,$($t:ty),+)=>{$($m.add_class::<$t>()?;)+}
}
macro_rules! functions {
    ($m:ident,$($f:ident),+)=>{$($m.add_function(wrap_pyfunction!($f,$m)?)?;)+}
}
macro_rules! view_as {
    ($native:ty,$class:ident) => {
        impl View for $native {
            fn view(&self, py: Python<'_>) -> Output {
                $class(self.clone()).into_py_any(py)
            }
        }
    };
}
macro_rules! record {
    ($name:ident,$native:ty,[$($field:ident),*] $($extra:tt)*)=>{
        #[pyclass(module="epcsaft._core",dict)]
        struct $name($native);
        view_as!($native,$name);
        #[pymethods]
        impl $name {
            $(#[getter] fn $field(&self,py:Python<'_>)->Output {self.0.$field.view(py)})*
            $($extra)*
        }
    }
}
macro_rules! domain_record {
    ($name:ident,$native:ty,[$($field:ident),*] $($extra:tt)*)=>{
        record!($name,$native,[$($field),*]
            #[getter] fn domain_violations(slf:&Bound<'_,Self>)->Output { domains::violations(slf.as_any()) }
            $($extra)*
        );
    }
}
fn describe(obj: &Bound<'_, PyAny>, name: &str, fields: &[&str]) -> PyResult<String> {
    let mut items = vec![];
    for key in fields {
        items.push(format!("{key}={}", obj.getattr(*key)?.repr()?));
    }
    Ok(format!("{name}({})", items.join(", ")))
}

mod actions;
mod diagnostics;
mod domains;
mod equilibrium;
mod errors;
mod model;
mod parameters;
mod records;
mod reference;
mod regression;
mod state;

#[pymodule]
fn _core(module: &Bound<'_, PyModule>) -> PyResult<()> {
    errors::register(module)?;
    diagnostics::register(module)?;
    parameters::register(module)?;
    domains::register(module)?;
    model::register(module)?;
    actions::register(module)?;
    state::register(module)?;
    records::register(module)?;
    reference::register(module)?;
    equilibrium::register(module)?;
    regression::register(module)
}
