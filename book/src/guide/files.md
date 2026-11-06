# Model files

```rust,noplayground
let model = fluxome::read("model.xml")?;                         // by extension
let (model, warnings) = fluxome::io::read_with_warnings("model.xml")?;
fluxome::write(&model, "model.json")?;                           // by extension
fluxome::io::write_sbml(&model, "model.xml")?;
```

`fluxome::read` and `fluxome::write` pick the format from the extension: `.json` for COBRA JSON, and `.xml` or `.sbml` for SBML. Use `read_with_warnings` to see what the reader skipped or changed; the command-line tool prints these warnings to stderr. Text that is already in memory goes to `io::json::parse` or `io::sbml::parse_with`, and `io::json::to_string` and `io::sbml::to_string` give a file's text.

## COBRA JSON

This is the format of cobrapy's `save_json_model` and of the [BiGG](http://bigg.ucsd.edu) downloads. fluxome reads and writes it.

- **Objective:** the format has no objective sense, so models are read as maximizing.
- **Metabolites:** a metabolite that reactions use but the file doesn't list is added, in order of first use.
- **Annotations:** values may be a string or a list of strings.
- **Order:** the order of metabolites within each reaction is kept, so a model survives a round trip unchanged.
- **Extension:** fluxome adds a top-level `constraints` list ([Extra constraints](constraints.md#in-files)) when the model has constraints. It is omitted otherwise, so such a file is plain cobrapy JSON.

## SBML

SBML encodes constraint-based models in two main ways. fluxome reads both, and writes the second:

| | Level 2, COBRA notes | Level 3, fbc package |
|---|---|---|
| Written by | COBRA Toolbox (older), early BiGG, many BioModels entries | BiGG, cobrapy, RAVEN, Human-GEM and most current tools |
| Flux bounds | `kineticLaw` parameters `LOWER_BOUND`, `UPPER_BOUND` | `fbc:lowerFluxBound` / `fbc:upperFluxBound` naming global parameters (fbc v2+); `fbc:listOfFluxBounds` (v1) |
| Objective | `kineticLaw` parameter `OBJECTIVE_COEFFICIENT` | `fbc:listOfObjectives`; the `activeObjective` is used, with its `maximize`/`minimize` type |
| Gene rules | notes: `GENE_ASSOCIATION: b0001 and b0002` | `fbc:geneProductAssociation` trees over `fbc:geneProduct`s |
| Formula, charge | notes `FORMULA:`, `CHARGE:` | `fbc:chemicalFormula`, `fbc:charge` |
| Extra constraints | — | `fbc:listOfUserDefinedConstraints` (fbc v3) |
| Subsystems | notes: `SUBSYSTEM: Glycolysis` | `groups:listOfGroups`, groups of kind `partonomy` (groups package) |

Where a file has both, the fbc and groups data win.

**How a file becomes a model:**

- **Boundary species** (`boundaryCondition="true"`) are dropped from reactions. They aren't balanced, so an exchange reaction written `glc_e → glc_b` becomes `glc_e →`.
- **Repeated species** in a reaction are summed, as SBML specifies. A reaction `X → X` therefore has no net stoichiometry and does nothing.
- **Missing bounds** become \\([-1000, 1000]\\) for a reversible reaction and \\([0, 1000]\\) otherwise. `reversible` defaults to true, as in SBML.
- **Bound values** `INF` and `-INF` become infinities. A bound parameter that doesn't exist gives a warning and the default.
- **Annotations:** `rdf:resource` URIs in the identifiers.org and `urn:miriam` forms become `annotation` entries, and `sboTerm` attributes are stored under `"sbo"`.

- **Subsystems:** a reaction in several partonomy groups gets the first one's name. Groups of other kinds are ignored.

Units, rules, events, initial assignments and kinetic laws (apart from the COBRA parameters) are ignored.

### Writing

`write_sbml` writes SBML Level 3 Version 1 with fbc version 2 (`fbc:strict="true"`), as cobrapy and BiGG do:

- **Species** with `fbc:charge` and `fbc:chemicalFormula`; compartments that species use but the model doesn't list are added.
- **Flux bounds** as global parameters. The common values share one, as in cobrapy: `cobra_default_lb` (−1000), `cobra_default_ub` (1000), `cobra_0_bound`, and `cobra_minus_inf`/`cobra_plus_inf` (`-INF`/`INF`). Other values get their own, such as `R_ATPM_lower_bound`. `reversible` is true when the lower bound is negative.
- **Objective:** one `fbc:objective`, maximize or minimize. A model with no objective coefficients has none.
- **Gene rules** as `fbc:geneProductAssociation` trees; genes as `fbc:geneProduct`s, with the id as `fbc:label`.
- **Subsystems** as `groups` package partonomies, one group per subsystem.
- **Annotations** as `bqbiol:is` identifiers.org URIs. A single valid `"sbo"` entry becomes the `sboTerm` attribute.
- **Constraints** as `userDefinedConstraint`s, with bounds and coefficients as parameters. Only a model with constraints is written with fbc version 3.
- **Ids** get the prefixes and `__NN__` escapes described below. An underscore is escaped too where it would make the escapes ambiguous (`a_(`, or a literal `__65__`).

A written model reads back the same, except that each reaction lists its substrates before its products.

### Ids

SBML ids can't contain characters such as `-` or `(`, so tools escape them, and most add a prefix by entity type. fluxome writes ids this way, and by default undoes it on reading, as cobrapy does:

- the prefixes `R_` (reactions), `M_` (species) and `G_` (gene products) are stripped;
- `__NN__` escapes, where NN is a decimal character code, are decoded: `EX_glc__40__e__41__` becomes `EX_glc(e)`. BiGG's `glc__D` has no digits between the underscores, so it stays as it is. Compartment and constraint ids are decoded too.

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
