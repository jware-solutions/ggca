use std::{env, path::Path};

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=PYO3_BUILD_EXTENSION_MODULE");

    if env::var("CARGO_CFG_TARGET_OS").as_deref() != Ok("linux")
        || env::var_os("HOST") != env::var_os("TARGET")
        || env::var_os("PYO3_BUILD_EXTENSION_MODULE").is_some()
    {
        return;
    }

    let python = pyo3_build_config::get();
    if !python.shared()
        || python.suppress_build_script_link_lines()
        || python.executable().is_none()
    {
        return;
    }
    let (Some(lib_dir), Some(lib_name)) = (python.lib_dir(), python.lib_name()) else {
        return;
    };
    let library = format!("lib{lib_name}.so");
    if Path::new(lib_dir).join(&library).is_file() {
        return;
    }

    // Some Linux distributions put the linker symlink in LIBPL instead of LIBDIR.
    let Ok(config_dir) = python
        .run_python_script("import sysconfig; print(sysconfig.get_config_var('LIBPL') or '')")
    else {
        return;
    };
    let config_dir = Path::new(config_dir.trim());
    if config_dir.is_absolute() && config_dir.join(library).is_file() {
        println!("cargo:rustc-link-search=native={}", config_dir.display());
    }
}
