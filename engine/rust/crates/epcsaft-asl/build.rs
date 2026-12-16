use std::{env, path::Path};

fn main() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let link = |arg: &str| println!("cargo::rustc-link-arg-cdylib={arg}");
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "linux" => {
            // rustc supplies the cdylib export list from no_mangle symbols.
            // A second anonymous version script is rejected by GNU ld.
            link("-Wl,--exclude-libs,ALL");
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
