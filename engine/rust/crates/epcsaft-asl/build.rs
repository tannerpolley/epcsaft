#![forbid(unsafe_code)]

use std::{env, ffi::OsString, path::Path, process::Command};

// Darwin merges export lists. Replace rustc's list so dependency no_mangle
// symbols pulled in by thin LTO stay private.
fn link_asl(mut args: Vec<OsString>) -> ! {
    let i = args
        .iter()
        .position(|a| a == "-exported_symbols_list")
        .expect("missing rustc cdylib export list");
    args[i] = "-exported_symbol".into();
    args[i + 1] = "_funcadd_ASL".into();
    args.push("-headerpad_max_install_names".into());
    let status = Command::new("ld").args(args).status().unwrap();
    std::process::exit(status.code().unwrap_or(1));
}

fn main() {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if !args.is_empty() {
        link_asl(args);
    }
    let engine = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
    let link = |arg: &str| println!("cargo::rustc-link-arg-cdylib={arg}");
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "linux" => {
            // rustc supplies the cdylib export list from no_mangle symbols.
            // A second anonymous version script is rejected by GNU ld.
            link("-Wl,--exclude-libs,ALL");
            link("-Wl,-z,nodelete");
        }
        "macos" => link(&format!(
            "-fuse-ld={}",
            env::current_exe().unwrap().display()
        )),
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
