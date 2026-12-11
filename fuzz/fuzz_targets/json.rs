//! COBRA JSON: reading never panics; a model that reads writes back to the
//! same model; a small one solves (or fails) without panicking.
#![no_main]

use fluxome::io::json;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(text) = std::str::from_utf8(data) else { return };
    let Ok(model) = json::parse(text) else { return };
    if model.num_reactions() <= 50 {
        let _ = model.fba();
    }
    let written = json::to_string(&model).expect("a model that was read can be written");
    let again = json::parse(&written).expect("a written model reads back");
    assert_eq!(model.reactions(), again.reactions());
    assert_eq!(model.metabolites(), again.metabolites());
    assert_eq!(model.genes(), again.genes());
    assert_eq!(model.constraints(), again.constraints());
});
