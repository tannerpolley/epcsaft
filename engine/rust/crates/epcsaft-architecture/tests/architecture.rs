#![forbid(unsafe_code)]

use std::{
    env, fs,
    path::PathBuf,
    process::Command,
    sync::atomic::{AtomicUsize, Ordering},
};

const BIN: &str = env!("CARGO_BIN_EXE_check_architecture");
const SAFE: &str = "#![forbid(unsafe_code)]\n";

struct Workspace(PathBuf);
impl Drop for Workspace {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Workspace {
    fn new() -> Self {
        static ID: AtomicUsize = AtomicUsize::new(0);
        let root = env::temp_dir().join(format!(
            "epcsaft-check-{}-{}",
            std::process::id(),
            ID.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&root).unwrap();
        fs::write(
            root.join("Cargo.toml"),
            "[workspace]\nmembers=['crates/*']\nresolver='3'\nexclude=['foreign']\n",
        )
        .unwrap();
        Self(root)
    }
    fn package(&self, name: &str, deps: &str) {
        self.source(name, "lib.rs", SAFE);
        fs::write(
            self.0.join(format!("crates/epcsaft-{name}/Cargo.toml")),
            format!("[package]\nname='epcsaft-{name}'\nversion='0.0.0'\nedition='2024'\n{deps}"),
        )
        .unwrap();
    }
    fn source(&self, name: &str, file: &str, src: &str) {
        let path = self.0.join(format!("crates/epcsaft-{name}/src/{file}"));
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(path, src).unwrap();
    }
    fn check(&self, expected: &[&str]) {
        assert!(
            Command::new(env!("CARGO"))
                .arg("generate-lockfile")
                .arg("--quiet")
                .arg("--offline")
                .current_dir(&self.0)
                .status()
                .unwrap()
                .success()
        );
        let out = Command::new(BIN)
            .arg("--workspace-root")
            .arg(&self.0)
            .output()
            .unwrap();
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert_eq!(out.status.success(), expected.is_empty(), "{stderr}");
        let lines: Vec<_> = stderr.lines().collect();
        assert_eq!(lines.len(), expected.len(), "{stderr}");
        for target in expected {
            assert!(
                lines.iter().any(|line| line.contains(target)),
                "missing {target} in {stderr}"
            );
        }
    }
}

#[test]
fn real_workspace() {
    let out = Command::new(BIN).output().unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn dependencies_include_inactive_renames_build_and_dev() {
    let w = Workspace::new();
    for name in ["eos", "props", "architecture"] {
        w.package(name, "");
    }
    w.package(
        "core",
        r#"
[dependencies]
epcsaft-eos={path='../epcsaft-eos'}
hidden={package='epcsaft-props',path='../epcsaft-props',optional=true}
[dev-dependencies]
tool={package='epcsaft-architecture',path='../epcsaft-architecture'}
[build-dependencies]
solver={package='ipopt',path='../../foreign/ipopt'}
pyo3={path='../../foreign/pyo3'}
native-sys={path='../../foreign/native-sys'}
"#,
    );
    w.package(
        "eq",
        "[dependencies]\nsolver={package='ipopt',path='../../foreign/ipopt',optional=true}",
    );
    for name in ["ipopt", "pyo3", "native-sys"] {
        let dir = w.0.join("foreign").join(name);
        fs::create_dir_all(dir.join("src")).unwrap();
        fs::write(dir.join("src/lib.rs"), "").unwrap();
        fs::write(
            dir.join("Cargo.toml"),
            format!("[package]\nname='{name}'\nversion='0.0.0'\nedition='2024'"),
        )
        .unwrap();
    }
    w.check(&[
        "dependency: epcsaft-core -> epcsaft-eos",
        "dependency: epcsaft-core -> epcsaft-props (hidden)",
        "reverse-architecture: epcsaft-core -> epcsaft-architecture",
        "foreign-dependency: epcsaft-core -> ipopt",
        "foreign-dependency: epcsaft-eq -> ipopt (solver)",
        "foreign-dependency: epcsaft-core -> pyo3",
        "foreign-dependency: epcsaft-core -> native-sys",
    ]);
}

#[test]
fn fit_and_surface_boundaries() {
    let w = Workspace::new();
    w.package("eq", "");
    w.package(
        "fit",
        "[dependencies]\nsolve={package='epcsaft-eq',path='../epcsaft-eq'}",
    );
    w.package("props", "");
    w.source("fit","good.rs","use solve::{declared::State, nlp::Backend}; pub use epcsaft_eq::declared::stability_measure;");
    w.source("props", "surface/mod.rs", "use crate::surface::*;");
    w.check(&[]);
    w.source(
        "fit",
        "bad.rs",
        r#"use epcsaft_eq::phase_discovery as discover;
pub use solve::{nlp::find_phases, declared::stability_search};
use epcsaft_eq::*;
fn f(){ solve::declared::stability_test(); }
use solve as bypass;
use solve::nlp::*;
use solve::unknown::Something;
fn g(){ api::phase_diagram(); }
use solve::declared as api;
pub use api::critical_loci;
"#,
    );
    w.source(
        "props",
        "lower.rs",
        r#"use crate::{surface as api};
pub use super::surface::State;
fn f(){surface::admit();}
use surface::*;
use crate as root;
use root::surface::Parameters;
"#,
    );
    w.check(&[
        "fit-eq: epcsaft_eq::phase_discovery",
        "fit-eq: solve::nlp::find_phases",
        "fit-eq: solve::declared::stability_search",
        "fit-eq: epcsaft_eq::*",
        "fit-eq: solve::declared::stability_test",
        "bad.rs:5: fit-eq: solve",
        "fit-eq: solve::nlp::*",
        "fit-eq: solve::unknown",
        "fit-eq: api::phase_diagram",
        "fit-eq: api::critical_loci",
        "surface: crate::surface",
        "surface: super::surface",
        "surface: surface::admit",
        "surface: surface::*",
        "surface: root::surface::Parameters",
    ]);
}

#[test]
fn unsafe_and_ffi() {
    let w = Workspace::new();
    w.package("py", "");
    w.package("core", "");
    w.package("architecture", "");
    w.package("asl", "");
    w.source("asl", "lib.rs", "#[allow(unsafe_code)] mod adapter {}");
    w.source("architecture", "tools.rs", "fn step1(x:f64)->bool{x<0.5}");
    w.check(&[]);
    w.source("architecture", "lib.rs", "");
    w.source("py", "lib.rs", "#![allow(unsafe_code)]");
    w.source("asl", "lib.rs", "#![allow(unsafe_code)]");
    w.source(
        "core",
        "bad.rs",
        r#"#[allow(unsafe_code)] fn a(){}
#[expect(unsafe_code)] fn b(){}
unsafe fn f(){}
unsafe trait T {}
unsafe impl T for X {}
fn g(){unsafe{}}
extern "C" {}
#[no_mangle] fn h(){}
#[unsafe(no_mangle)] fn i(){}
#[cfg_attr(test, allow(unsafe_code))] fn j(){}
"#,
    );
    w.check(&[
        "unsafe-root: missing",
        "epcsaft-asl/src/lib.rs:1: unsafe-root: crate-wide",
        "epcsaft-py/src/lib.rs:1: unsafe-root: missing",
        "epcsaft-py/src/lib.rs:1: unsafe: unsafe lint override",
        "bad.rs:1: unsafe",
        "bad.rs:2: unsafe",
        "bad.rs:3: unsafe",
        "bad.rs:4: unsafe",
        "bad.rs:5: unsafe",
        "bad.rs:6: unsafe",
        "bad.rs:7: unsafe",
        "bad.rs:7: foreign",
        "bad.rs:8: foreign",
        "bad.rs:9: foreign",
        "bad.rs:10: unsafe",
    ]);
}

#[test]
fn comparisons_only_in_production() {
    let w = Workspace::new();
    w.package("core", "");
    let comparison = "fn f(x:f64)->bool{x<1e-12}";
    for file in ["numerical_policy.rs", "physical_constants.rs"] {
        w.source("core", file, comparison);
    }
    w.source(
        "core",
        "good.rs",
        r#"const COEFF:f64=0.125;
fn sign(x:f64,y:f64)->bool{x>0.0 && y<=-1.0_f64 && x != -0.0 && y == 1f64 && x != 10e-1}
#[cfg(test)] mod tests {fn f(){let _=x>1.2;}}
#[cfg(test)] fn f(){let _=x>1.2;}
// x < 1e-12
"#,
    );
    w.check(&[]);
    w.source("core","bad.rs","fn f(){let _=x < 1e-12 || 0.5f64 >= y || z > -1_0.5e-3_f64 || x != (2f32) || x == 1_000.0 || x < 1e-400;}");
    w.check(&[
        "threshold: 1e-12",
        "threshold: 0.5f64",
        "threshold: 1_0.5e-3_f64",
        "threshold: 2f32",
        "threshold: 1_000.0",
        "threshold: 1e-400",
    ]);
}

#[test]
fn declarations_only() {
    let w = Workspace::new();
    w.package("core", "");
    w.source("core","good.rs","/// Held et al. (2014)\nfn threshold(withheld:f64){let steps=1;let text=\"GREPE Provider step_2\";}");
    w.check(&[]);
    w.source(
        "core",
        "bad.rs",
        r#"struct HeldModel { grepe_step:f64 }
enum MyProvider {Step2}
fn step_2_init(held_back:f64){let step1=1;}
type Held2=bool;
trait GREPE {}
mod provider {}
const HELD:f64=1.0;
static STEP_3:bool=true;"#,
    );
    w.check(&[
        "HeldModel",
        "grepe_step",
        "MyProvider",
        "Step2",
        "step_2_init",
        "held_back",
        "step1",
        "Held2",
        "GREPE",
        "provider",
        "HELD",
        "STEP_3",
    ]);
}

#[test]
fn foreign_walk_stops_at_workspace_members() {
    let w = Workspace::new();
    for (name, extra) in [
        (
            "rug",
            "[dependencies]\ngmp-mpfr-sys={path='../gmp-mpfr-sys'}",
        ),
        ("gmp-mpfr-sys", "links='gmp'"),
    ] {
        let dir = w.0.join("foreign").join(name);
        fs::create_dir_all(dir.join("src")).unwrap();
        fs::write(dir.join("src/lib.rs"), "").unwrap();
        fs::write(dir.join("build.rs"), "fn main() {}").unwrap();
        fs::write(
            dir.join("Cargo.toml"),
            format!("[package]\nname='{name}'\nversion='0.0.0'\n{extra}"),
        )
        .unwrap();
    }
    let rug = "[dependencies]\nrug={path='../../foreign/rug'}";
    w.package("eq", rug);
    w.package("fit", "[dependencies]\nepcsaft-eq={path='../epcsaft-eq'}");
    w.check(&["foreign-dependency: epcsaft-eq -> gmp-mpfr-sys"]);
    w.package("core", rug);
    w.check(&[
        "foreign-dependency: epcsaft-core -> gmp-mpfr-sys",
        "foreign-dependency: epcsaft-eq -> gmp-mpfr-sys",
    ]);
}

#[test]
fn scaled_comparisons() {
    let w = Workspace::new();
    w.package("core", "");
    w.source(
        "core",
        "scaled.rs",
        r#"fn f(){
let _=x.abs() <= 1e-12 * s;
let _=1e-12 * s >= x.abs();
let _=1e-8 * s > x;
let _=x < 1e-8 * s;
let _=x - 1e-9 < s;
let _=s > x - 1e-9;
let _=x < s.max(1e-12);
let _=s.max(1e-12) > x;
let _=x < 1e-6 as f32;
let _=1e-6 as f32 > x;
let _=x != *&f(0.1).values[i];
}"#,
    );
    let expected: Vec<_> = (2..=12)
        .map(|i| format!("scaled.rs:{i}: threshold"))
        .collect();
    w.check(&expected.iter().map(String::as_str).collect::<Vec<_>>());
}

#[test]
fn local_reexports() {
    let w = Workspace::new();
    w.package("fit", "");
    w.source(
        "fit",
        "a.rs",
        r#"pub use epcsaft_eq::declared as api;
fn f(){self::api::find_phases();}
use self::api::*;
"#,
    );
    w.source(
        "fit",
        "b.rs",
        r#"use crate::a::api::find_phases;
use super::a::api::stability_search;
fn g(){crate::a::api::phase_diagram();}
use crate::a::api::*;
use super::a::api::*;
"#,
    );
    w.check(&[
        "fit-eq: self::api::find_phases",
        "fit-eq: self::api::*",
        "fit-eq: crate::a::api::find_phases",
        "fit-eq: super::a::api::stability_search",
        "fit-eq: crate::a::api::phase_diagram",
        "fit-eq: crate::a::api::*",
        "fit-eq: super::a::api::*",
    ]);
}

#[test]
fn test_items_and_local_surface_are_allowed() {
    let w = Workspace::new();
    w.package("props", "");
    w.source(
        "props",
        "lib.rs",
        &format!(
            "{SAFE}#[cfg(test)] mod tests;
#[cfg(test)] impl X {{ fn f() {{let _=y < 1e-3;}} }}
#[cfg(test)] struct HeldModel;
fn f(surface:f64)->f64 {{ surface + 1.0 }}"
        ),
    );
    w.source("props", "tests.rs", "fn test(){let _=y < 1e-3;}");
    w.check(&[]);
    w.source("props", "bad.rs", "mod surface;");
    w.check(&["surface: mod surface"]);
}

#[test]
fn retired_aliases_generics_and_macros() {
    let w = Workspace::new();
    w.package("core", "");
    w.source("core","bad.rs","pub use model::X as HeldModel; fn g<Provider,const GREPE:usize>(){} macro_rules! step_2 {()=>{}}");
    w.check(&["HeldModel", "Provider", "GREPE", "step_2"]);
}
