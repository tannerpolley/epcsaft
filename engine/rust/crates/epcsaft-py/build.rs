#![forbid(unsafe_code)]

use std::env;

fn main() {
    if env::var_os("CARGO_FEATURE_EXTENSION_MODULE").is_none() {
        return;
    }
    let link = |arg: &str| println!("cargo::rustc-link-arg-cdylib={arg}");
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "linux" => {
            // Thin LTO turns dependency code into object files, so excluding
            // archives alone cannot hide feral's no_mangle C entry points.
            let map = concat!(env!("CARGO_MANIFEST_DIR"), "/core.map");
            println!("cargo::rerun-if-changed={map}");
            link("-Wl,--exclude-libs,ALL");
            link(&format!("-Wl,--version-script={map}"));
        }
        "macos" => link("-Wl,-exported_symbol,_PyInit__core"),
        "windows" if env::var("CARGO_CFG_TARGET_ENV").unwrap() == "msvc" => {
            link("/EXPORT:PyInit__core");
        }
        _ => {}
    }
}
