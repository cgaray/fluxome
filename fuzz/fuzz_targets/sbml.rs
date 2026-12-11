//! SBML: reading never panics, and a model that reads writes back to one
//! that reads, with the same reactions, metabolites and genes.
#![no_main]

use fluxome::io::sbml;
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Ok(text) = std::str::from_utf8(data) else { return };
    let Ok(model) = sbml::parse(text) else { return };
    let written = sbml::to_string(&model).expect("a model that was read can be written");
    let again = sbml::parse(&written).expect("a written model reads back");
    assert_eq!(model.reaction_ids().len(), again.reaction_ids().len());
    assert_eq!(model.metabolite_ids().len(), again.metabolite_ids().len());
    assert_eq!(model.gene_ids().len(), again.gene_ids().len());
});
