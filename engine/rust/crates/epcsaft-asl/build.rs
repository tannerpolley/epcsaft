use std::{env, path::Path};

fn main() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let link = |arg: &str| println!("cargo::rustc-link-arg-cdylib={arg}");
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "linux" => {
            let map = engine.join("build/subprojects/packagefiles/asl/asl.exports");
            println!("cargo::rerun-if-changed={}", map.display());
            link(&format!("-Wl,--version-script={}", map.display()));
            link("-Wl,-z,nodelete");
        }
        "macos" => link("-Wl,-exported_symbol,_funcadd_ASL"),
        "windows" => {
            let def = engine.join("asl.def");
            println!("cargo::rerun-if-changed={}", def.display());
            if env::var("CARGO_CFG_TARGET_ENV").unwrap() == "msvc" {
                link(&format!("/DEF:{}", def.display()));
            } else {
                link(def.to_str().unwrap());
            }
        }
        _ => {}
    }
}
