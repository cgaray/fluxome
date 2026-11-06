# Model files

```rust,noplayground
let model = fluxome::read("model.xml")?;                         // by extension
let (model, warnings) = fluxome::io::read_with_warnings("model.xml")?;
fluxome::io::write_json(&model, "model.json")?;
```

`fluxome::read` picks the reader from the extension: `.json` for COBRA JSON, and `.xml` or `.sbml` for SBML. Use `read_with_warnings` to see what the reader skipped or changed; the command-line tool prints these warnings to stderr. Text that is already in memory goes to `io::json::parse` or `io::sbml::parse_with`.

## COBRA JSON

This is the format of cobrapy's `save_json_model` and of the [BiGG](http://bigg.ucsd.edu) downloads. fluxome reads and writes it.

- **Objective:** the format has no objective sense, so models are read as maximizing.
- **Metabolites:** a metabolite that reactions use but the file doesn't list is added, in order of first use.
- **Annotations:** values may be a string or a list of strings.
- **Order:** the order of metabolites within each reaction is kept, so a model survives a round trip unchanged.
- **Extension:** fluxome adds a top-level `constraints` list ([Extra constraints](constraints.md#in-files)) when the model has constraints. It is omitted otherwise, so such a file is plain cobrapy JSON.

## SBML

SBML encodes constraint-based models in two main ways, and fluxome reads both:

| | Level 2, COBRA notes | Level 3, fbc package |
|---|---|---|
| Written by | COBRA Toolbox (older), early BiGG, many BioModels entries | BiGG, cobrapy, RAVEN, Human-GEM and most current tools |
| Flux bounds | `kineticLaw` parameters `LOWER_BOUND`, `UPPER_BOUND` | `fbc:lowerFluxBound` / `fbc:upperFluxBound` naming global parameters (fbc v2+); `fbc:listOfFluxBounds` (v1) |
| Objective | `kineticLaw` parameter `OBJECTIVE_COEFFICIENT` | `fbc:listOfObjectives`; the `activeObjective` is used, with its `maximize`/`minimize` type |
| Gene rules | notes: `GENE_ASSOCIATION: b0001 and b0002` | `fbc:geneProductAssociation` trees over `fbc:geneProduct`s |
| Formula, charge | notes `FORMULA:`, `CHARGE:` | `fbc:chemicalFormula`, `fbc:charge` |
| Extra constraints | — | `fbc:listOfUserDefinedConstraints` (fbc v3) |

Where a file has both, the fbc data wins. Notes also give a reaction's `SUBSYSTEM`.

**How a file becomes a model:**

- **Boundary species** (`boundaryCondition="true"`) are dropped from reactions. They aren't balanced, so an exchange reaction written `glc_e → glc_b` becomes `glc_e →`.
- **Repeated species** in a reaction are summed, as SBML specifies. A reaction `X → X` therefore has no net stoichiometry and does nothing.
- **Missing bounds** become \\([-1000, 1000]\\) for a reversible reaction and \\([0, 1000]\\) otherwise. `reversible` defaults to true, as in SBML.
- **Bound values** `INF` and `-INF` become infinities. A bound parameter that doesn't exist gives a warning and the default.
- **Annotations:** `rdf:resource` URIs in the identifiers.org and `urn:miriam` forms become `annotation` entries, and `sboTerm` attributes are stored under `"sbo"`.

Units, rules, events, initial assignments and kinetic laws (apart from the COBRA parameters) are ignored, and so is the groups package for now. fluxome can't write SBML yet.

### Ids

SBML ids can't contain characters such as `-` or `(`, so tools escape them, and most add a prefix by entity type. By default fluxome undoes this as cobrapy does:

- the prefixes `R_` (reactions), `M_` (species) and `G_` (gene products) are stripped;
- `__NN__` escapes, where NN is a decimal character code, are decoded: `EX_glc__40__e__41__` becomes `EX_glc(e)`. BiGG's `glc__D` has no digits between the underscores, so it stays as it is.

If cleaning would give two entities the same id, both keep their original ids, with a warning. The *M. tuberculosis* model of Colijn et al. (2009), for example, has both `M_ADP` and `ADP`. Turn the cleanup off with `SbmlOptions`:

```rust,noplayground
use fluxome::io::sbml::{SbmlOptions, parse_with};

let options = SbmlOptions { strip_prefixes: false, decode_ids: false };
let read = parse_with(&text, &options)?;
for w in &read.warnings {
    eprintln!("warning: {w}");
}
let model = read.model;
```
