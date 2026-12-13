# Model files

```rust,noplayground
let model = fluxome::read("model.xml")?;                         // by extension
let (model, warnings) = fluxome::io::read_with_warnings("model.xml")?;
fluxome::write(&model, "model.json")?;                           // by extension
fluxome::io::write_sbml(&model, "model.xml")?;
fluxome::write(&model, "model.mat")?;                            // COBRA Toolbox
```

`fluxome::read` and `fluxome::write` pick the format from the extension: `.json` for COBRA JSON, `.xml` or `.sbml` for SBML, and `.mat` for COBRA Toolbox MATLAB files. A trailing `.gz` (BiGG's `iML1515.xml.gz`) means the file is gzipped, for reading and writing. Use `read_with_warnings` to see what the reader skipped or changed; the command-line tool prints these warnings to stderr. Text that is already in memory goes to `io::json::parse` or `io::sbml::parse_with`, and `io::json::to_string` and `io::sbml::to_string` give a file's text. For MATLAB files, the bytes go to `io::mat::parse_with`, and `io::mat::to_bytes` gives them.

Compressed inputs have a 512 MiB expansion limit per gzip file (all members combined) and a separate 512 MiB limit across compressed MAT variables. Fluxome checks zlib checksums and rejects incomplete streams. MAT arrays can nest up to 64 levels below the top array. XML can have up to 256 open elements.

The model has its own `annotation` and `notes` fields in Rust and Python. JSON and SBML carry these separately from the fields on individual entries. In Python, assign the edited dictionary back to the model. MAT omits both model fields and counts them in its export warning.

### Before converting

The CLI prints export warnings to stderr. Python's `model.write(path)` issues a `UserWarning` before writing. In Rust, call `fluxome::io::write_warnings(&model, path)?` to inspect the risks before deciding whether to write. These checks cover known cases. A quiet export does not guarantee that another tool will interpret every field the same way.

| Destination | What to check |
|---|---|
| JSON | COBRApy 0.32.1 reads a minimizing Fluxome JSON file as maximizing. It can also ignore extra constraints. |
| SBML | With no objective terms, Fluxome writes no objective and loses the direction. |
| MAT | The warning counts omitted notes and unsupported annotation fields. Check bracketed IDs, incomplete compartment assignments and whether the receiving tool reads coupling constraints. |

For minimization, use SBML or MAT with a nonempty objective. For notes and custom annotations, keep the original JSON.

Charges must be whole numbers from −2,147,483,648 to 2,147,483,647. Fluxome rejects fractional and out-of-range charges. In MAT files, NaN means the charge is missing.

## COBRA JSON

This is the format of cobrapy's `save_json_model` and of the [BiGG](http://bigg.ucsd.edu) downloads. fluxome reads and writes it.

- **Objective direction** defaults to maximization. For minimization, Fluxome writes `"objective_direction": "min"`. Other tools may reject this extension or ignore it and maximize instead. Use SBML or MAT to exchange a minimization model with other tools.
- **Duplicate keys** in compartments, coefficient maps, annotations and notes cause a read error. Each key must occur only once in its map.
- **Metabolites:** a metabolite that reactions use but the file doesn't list is added, in order of first use.
- **Annotations:** values may be a string or a list of strings.
- **Notes** of the model, reactions, metabolites and genes (BiGG's `original_bigg_ids`) are kept as text or lists of text; other JSON values are kept as their JSON text.
- **Order:** the order of metabolites within each reaction is kept, so a model survives a round trip unchanged.
- **Extension:** fluxome adds a top-level `constraints` list ([Extra constraints](constraints.md#in-files)) when the model has constraints. It is omitted otherwise.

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

Flatten hierarchical SBML files before importing them. Fluxome rejects submodels and model definitions because combining their separate ID spaces can change the meaning of a file.

**How a file becomes a model:**

- **Boundary species** (`boundaryCondition="true"`) are dropped from reactions. They aren't balanced, so an exchange reaction written `glc_e → glc_b` becomes `glc_e →`.
- **Repeated species** in a reaction are summed, as SBML specifies. A reaction `X → X` therefore has no net stoichiometry and does nothing.
- **Missing bounds** become \\([-1000, 1000]\\) for a reversible reaction and \\([0, 1000]\\) otherwise. `reversible` defaults to true, as in SBML.
- **Bound values** `INF` and `-INF` become infinities. A bound parameter that doesn't exist gives a warning and the default.
- **Annotations:** `rdf:resource` URIs in the identifiers.org and `urn:miriam` forms become `annotation` entries, and `sboTerm` attributes are stored under `"sbo"`.
- **Notes:** paragraphs `key: value` in the notes of the model, species, reactions and gene products become notes, except the COBRA keys in the table above, which fill those fields. A value written as a list, `["a", "b"]` or cobrapy's `['a', 'b']`, becomes a list.

- **Subsystems:** a reaction in several partonomy groups gets the first one's name. Groups of other kinds are ignored.

Units, rules, events, initial assignments and kinetic laws (apart from the COBRA parameters) are ignored. The reader warns about MathML equations outside notes or annotations.

For model-level references, Fluxome reads the standard RDF description of the model. Repeated references to the same identifier are kept once. Private application data, formatting, authorship history and the relationships between references (RDF qualifiers) do not fit the flat annotation map. The reader warns when it encounters such metadata. Keep the original file if you need it.

### Writing

SBML export requires at least one reaction.

`write_sbml` writes SBML Level 3 Version 1 with fbc version 2 (`fbc:strict="true"`), as cobrapy and BiGG do:

- **Species** with `fbc:charge` and `fbc:chemicalFormula`; compartments that species use but the model doesn't list are added.
- **Flux bounds** as global parameters. The common values share one, as in cobrapy: `cobra_default_lb` (−1000), `cobra_default_ub` (1000), `cobra_0_bound`, and `cobra_minus_inf`/`cobra_plus_inf` (`-INF`/`INF`). Other values get their own, such as `R_ATPM_lower_bound`. `reversible` is true when the lower bound is negative.
- **Objective:** one `fbc:objective`, maximize or minimize. A model with no objective coefficients has none.
- **Gene rules** as `fbc:geneProductAssociation` trees; genes as `fbc:geneProduct`s, with the id as `fbc:label`.
- **Subsystems** as `groups` package partonomies, one group per subsystem.
- **Annotations** as `bqbiol:is` identifiers.org URIs. A single valid `"sbo"` entry becomes the `sboTerm` attribute.
- **Notes** as XHTML paragraphs `key: value`, as cobrapy writes them; a list as `["a", "b"]`.
- **Constraints** as `userDefinedConstraint`s, with bounds and coefficients as parameters. Only a model with constraints is written with fbc version 3.
- **Ids** get the prefixes and `__NN__` escapes described below. An underscore is escaped too where it would make the escapes ambiguous (`a_(`, or a literal `__65__`).

On reading, substrates precede products. An empty objective defaults to maximization.

### Ids

SBML ids can't contain characters such as `-` or `(`, so tools escape them, and most add a prefix by entity type. fluxome writes ids this way, and by default undoes it on reading, as cobrapy does:

- the prefixes `R_` (reactions), `M_` (species) and `G_` (gene products) are stripped;
- `__NN__` escapes, where NN is a decimal character code, are decoded: `EX_glc__40__e__41__` becomes `EX_glc(e)`. BiGG's `glc__D` has no digits between the underscores, so it stays as it is. Compartment and constraint ids are decoded too.

If cleaning would give two entities the same id, both keep their original ids, with a warning. This also protects chains such as `x`, `R_x`, `R_R_x`. On export, a model, compartment or constraint id that conflicts with a generated id is escaped. If no distinct spelling is available, export fails before replacing the destination. The *M. tuberculosis* model of Colijn et al. (2009), for example, has both `M_ADP` and `ADP`. Turn the cleanup off with `SbmlOptions`:

```rust,noplayground
use fluxome::io::sbml::{SbmlOptions, parse_with};

let options = SbmlOptions { strip_prefixes: false, decode_ids: false };
let read = parse_with(&text, &options)?;
for w in &read.warnings {
    eprintln!("warning: {w}");
}
let model = read.model;
```

## MATLAB (COBRA Toolbox)

The COBRA Toolbox keeps a model as a MATLAB struct and saves it in a `.mat` file. VMH (Recon3D, AGORA, the whole-body models) and BiGG offer models in this form. fluxome reads and writes these files itself, without MATLAB, scipy or an HDF5 library.

```rust,noplayground
use fluxome::io::mat::{MatOptions, parse_with};

let model = fluxome::read("Recon3D.mat")?;
// a chosen variable, and ids as written
let options = MatOptions { variable: Some("model".into()), rewrite_met_ids: false };
let read = parse_with(&bytes, &options)?;
for w in &read.warnings {
    eprintln!("warning: {w}");
}
```

**Versions.** MAT-file versions 5, 6 and 7 are read, compressed or not, in either byte order. Version 7.3 files are HDF5, and fluxome stops with an error naming the format. Re-save such a file in MATLAB with `save('model.mat', 'model', '-v7')`.

**Which variable.** The model is the first struct that has `S`, `rxns` and `mets` fields, or the one named in `MatOptions::variable`. A file saved with `save(..., '-struct', 'model')`, whose variables are the fields themselves, works too.

**Fields read:**

| Model | Fields |
|---|---|
| Reactions | `rxns`, `S` (sparse or dense), `lb`, `ub`, `rxnNames`, `subSystems` |
| Objective | `c`; maximized unless `osenseStr` is `'min'` or `osense` is 1 |
| Gene rules | `grRules`, or else `rules` (`x(1) \| x(2) & x(3)`) with `genes` |
| Metabolites | `mets`, `metNames`, `metFormulas`, `metCharges` (or `metCharge`) |
| Compartments | `comps`, `compNames` and `metComps`; without `metComps`, the metabolite id's suffix: `atp[c]`, `atp(c)` or `atp_c` |
| Genes | `genes`, `geneNames` |
| Model | `modelID` (else the variable's name, else `description`), `modelName` (else `description`) |
| Constraints | `C`, `d`, `dsense`, `ctrs`, `ctrNames` |
| Annotations | `metKEGGID`, `metCHEBIID`, `metHMDBID`, `metInChIString`, `metMetaNetXID`, `rxnECNumbers`, `rxnKEGGID`, `rxnRheaID`, `geneEntrezID`, `geneUniprotID` and others, as in cobrapy |

`rxns`, `mets`, `S`, `lb` and `ub` are required. Without `c`, the objective is zero, with a warning.

**How a file becomes a model:**

- **Metabolite ids:** `atp[c]` becomes `atp_c`, the form BiGG and fluxome's other formats use. If that would give two metabolites the same id, both keep their ids, with a warning. Turn this off with `MatOptions { rewrite_met_ids: false, .. }`. cobrapy 0.32 keeps `atp[c]`.
- **Coupling constraints:** each row of `C v ⋚ d` becomes a [constraint](constraints.md). `dsense` gives the sense: `'L'` for ≤, `'G'` for ≥, `'E'` for =. Whole-body and community models store their coupling this way.
- **`b` and `csense`** are checked and ignored: fluxome balances every metabolite, \(S v = 0\). A nonzero `b` or a `csense` other than `'E'` gives a warning. Extra variables (`E`, `evars`) are ignored with a warning too.
- **Subsystems:** `subSystems` may be a cell of text or, as in Recon3D, a cell of cells. A reaction with several subsystems gets the first.
- **Annotations:** the values of annotation fields are split at `", "`. EC numbers are split at spaces, commas and `or`. ChEBI and SBO ids that are bare numbers get their `CHEBI:` and `SBO:` prefixes. Field names are matched ignoring case, so `metChEBIID` works as well as `metCHEBIID`.
- **Text:** Cell arrays preserve spaces around IDs. Fixed-width character matrices lose their trailing padding. Char data in UTF-16 and UTF-8 are both read.

### Writing

MAT export requires at least one reaction and one metabolite.

`write` with a `.mat` path, `io::write_mat` and `io::mat::to_bytes` write a compressed version 7 file, as MATLAB saves by default. `io::mat::to_bytes_uncompressed` writes version 6. The file has one struct variable, named after the model id if that is a valid MATLAB name and `model` otherwise, with these fields:

- `mets`, `metNames`, `metFormulas`, `metCharges` (NaN where there is no charge), `comps`, `compNames`, `metComps`;
- `genes`, `geneNames` (if any gene has a name);
- `rxns`, `rxnNames`, `grRules`, `rules` (the `x(1) | x(2)` form, which many COBRA Toolbox functions use), `subSystems`;
- `S` (sparse), `lb`, `ub`, `c`, `osenseStr`, `b` (zeros) and `csense` (all `'E'`);
- annotation fields for the namespaces in the table above;
- `C`, `d`, `dsense`, `ctrs`, `ctrNames` when the model has constraints. A constraint with both bounds finite and different becomes two rows, `id_lower` (≥) and `id_upper` (≤), which fluxome joins again on reading;
- `modelID`, `modelName`, `description`.

MAT drops notes and annotations in other namespaces. The order of each reaction's metabolites follows `S`. If any compartment assignment is missing, the writer omits `metComps` and the reader infers assignments from IDs. cobrapy 0.32 reads the files; it ignores the coupling constraints.
