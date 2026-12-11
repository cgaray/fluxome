//! Finds an installed GLPK for the `glpk` feature; does nothing otherwise.

use std::env;
use std::path::Path;

fn main() {
    println!("cargo:rerun-if-env-changed=GLPK_LIB_DIR");
    if env::var_os("CARGO_FEATURE_GLPK").is_none() {
        return;
    }
    if let Some(dir) = env::var_os("GLPK_LIB_DIR") {
        println!("cargo:rustc-link-search=native={}", Path::new(&dir).display());
        return;
    }
    // Homebrew's prefixes aren't on the linker's default path; the system
    // library directories (Debian's libglpk-dev) are
    for dir in ["/opt/homebrew/lib", "/usr/local/lib"] {
        let dir = Path::new(dir);
        if ["libglpk.dylib", "libglpk.so", "libglpk.a"].iter().any(|f| dir.join(f).exists()) {
            println!("cargo:rustc-link-search=native={}", dir.display());
        }
    }
}
