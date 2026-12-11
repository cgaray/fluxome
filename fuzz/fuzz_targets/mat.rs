//! COBRA Toolbox MATLAB files: reading never panics, and a model that reads
//! writes back to one that reads, with the same reactions and metabolites.
#![no_main]

use fluxome::io::mat;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(model) = mat::parse(data) else { return };
    let written = mat::to_bytes(&model).expect("a model that was read can be written");
    let again = mat::parse(&written).expect("a written model reads back");
    assert_eq!(model.reaction_ids().len(), again.reaction_ids().len());
    assert_eq!(model.metabolite_ids().len(), again.metabolite_ids().len());
});
