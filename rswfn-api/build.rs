fn main() {
    println!("cargo:rerun-if-changed=src/c2rust_shims.c");
    let target_os = std::env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    let target_env = std::env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    // Windows/MSVC 缺少 POSIX 符号；musl 没有 execinfo.h，需要补 backtrace 空桩。
    if target_os == "windows" || target_env == "musl" {
        cc::Build::new().file("src/c2rust_shims.c").compile("c2rust_shims");
    }
    if target_os == "windows" {
        // MSVC's modern UCRT keeps printf/fprintf/sprintf/sscanf in this lib.
        println!("cargo:rustc-link-lib=legacy_stdio_definitions");
    }
}
