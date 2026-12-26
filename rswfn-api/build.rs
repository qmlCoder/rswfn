fn main() {
    println!("cargo:rerun-if-changed=src/c2rust_shims.c");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        cc::Build::new().file("src/c2rust_shims.c").compile("c2rust_shims");
        // MSVC's modern UCRT keeps printf/fprintf/sprintf/sscanf in this lib.
        println!("cargo:rustc-link-lib=legacy_stdio_definitions");
    }
}
