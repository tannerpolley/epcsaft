#![forbid(unsafe_code)]

use std::{env, ffi::OsString, process::Command};

// Thin LTO can put dependency no_mangle functions in ordinary object files.
// Replace rustc's export list in the final link. GNU ld rejects a second
// anonymous script, and Darwin merges multiple export lists.
fn link_extension(mut args: Vec<OsString>) {
    let linker = if let Some(i) = args.iter().position(|a| a == "-exported_symbols_list") {
        args[i] = "-exported_symbol".into();
        args[i + 1] = "_PyInit__core".into();
        args.push("-headerpad_max_install_names".into());
        OsString::from("ld")
    } else {
        // GCC's -wrapper passes the actual linker driver as the first argument.
        let linker = args.remove(0);
        let script = args
            .iter_mut()
            .find(|a| a.as_encoded_bytes().starts_with(b"--version-script="))
            .expect("missing rustc cdylib version script");
        *script = concat!("--version-script=", env!("CARGO_MANIFEST_DIR"), "/core.map").into();
        linker
    };
    let status = Command::new(linker).args(args).status().unwrap();
    std::process::exit(status.code().unwrap_or(1));
}

fn main() {
    let args: Vec<_> = env::args_os().skip(1).collect();
    if !args.is_empty() {
        link_extension(args);
        return;
    }
    if env::var_os("CARGO_FEATURE_EXTENSION_MODULE").is_none() {
        return;
    }
    let link = |arg: &str| println!("cargo::rustc-link-arg-cdylib={arg}");
    let wrapper = env::current_exe().unwrap();
    match env::var("CARGO_CFG_TARGET_OS").unwrap().as_str() {
        "linux" => {
            println!("cargo::rerun-if-changed=core.map");
            link("-wrapper");
            link(wrapper.to_str().unwrap());
        }
        "macos" => link(&format!("-fuse-ld={}", wrapper.display())),
        "windows" if env::var("CARGO_CFG_TARGET_ENV").unwrap() == "msvc" => {
            let def = concat!(env!("CARGO_MANIFEST_DIR"), "/core.def");
            println!("cargo::rerun-if-changed={def}");
            link(&format!("/DEF:{def}"));
        }
        _ => {}
    }
}
