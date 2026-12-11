// The fluxome version, for the page's header.
fn main() {
    let manifest = std::fs::read_to_string("../../Cargo.toml").expect("workspace manifest");
    let version = manifest.lines().find_map(|l| l.strip_prefix("version = \"")).and_then(|v| v.strip_suffix('"')).expect("workspace version");
    println!("cargo:rustc-env=FLUXOME_VERSION={version}");
    println!("cargo:rerun-if-changed=../../Cargo.toml");
}
