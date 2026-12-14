//! COBRA Toolbox MATLAB files (`.mat`): a reader of MAT-file versions 5, 6
//! and 7 (Level 5, with or without compression), and a writer of version 7.
//!
//! The model is a MATLAB struct with the COBRA Toolbox's fields. The reader
//! takes the first struct variable that has `S`, `rxns` and `mets` fields
//! (or the one named in [`MatOptions::variable`]); a file saved with
//! `save(..., '-struct', 'model')`, whose variables are the fields, works too.
//!
//! - **Required:** `rxns`, `mets`, `S` (sparse or dense), `lb`, `ub`. A
//!   missing `c` gives a warning and an objective of zero.
//! - **Objective:** `c`, maximized unless `osenseStr` is `'min'` or `osense`
//!   is 1.
//! - **Metabolites:** `metNames`, `metFormulas`, `metCharges` (or the older
//!   `metCharge`; NaN is no charge), and compartments from `comps`,
//!   `compNames` and `metComps`. Without `metComps`, a metabolite's
//!   compartment comes from its id: `atp[c]`, `atp(c)` or `atp_c`.
//! - **Metabolite ids:** by default `atp[c]` becomes `atp_c`, the BiGG form
//!   ([`MatOptions::rewrite_met_ids`]).
//! - **Reactions:** `rxnNames`, `subSystems` (a cell of text, or of cells of
//!   text as in Recon3D, of which the first is used) and gene rules from
//!   `grRules`, or else from `rules` (`x(1) | x(2)`) and `genes`.
//! - **Genes:** `genes` and `geneNames`.
//! - **Annotations:** fields such as `metKEGGID`, `metCHEBIID`, `metHMDBID`,
//!   `metInChIString`, `rxnECNumbers`, `rxnKEGGID` and `geneEntrezID` become
//!   [`crate::Annotation`] entries under identifiers.org namespaces, as
//!   cobrapy names them. Field names are matched ignoring case, and values
//!   are split at `", "`.
//! - **Coupling constraints:** the rows of `C v (dsense) d`, named by `ctrs`
//!   and `ctrNames`, become [`crate::Constraint`]s.
//! - **Ignored, with a warning:** a nonzero `b` or a `csense` other than
//!   `'E'` (fluxome balances every metabolite, `S v = 0`), and extra
//!   variables (`E`, `evars`).
//!
//! MAT-file v7.3 is HDF5 and isn't read: re-save such a file with
//! `save(file, 'model', '-v7')`.
//!
//! The writer ([`to_bytes`]) writes the fields above, with `rules` as well as
//! `grRules`, `csense` and `b` for `S v = 0`, and `osenseStr`. The struct
//! variable is named after the model id when that is a valid MATLAB name,
//! else `model`. Annotations are written for the namespaces in the table
//! above; others are dropped.

use std::collections::{HashMap, HashSet};
use std::io::Write;

use flate2::Compression;
use flate2::write::ZlibEncoder;
use flate2::{Decompress, FlushDecompress, Status};

use crate::{Annotation, Compartment, Constraint, Error, Gene, Metabolite, Model, Reaction};

#[derive(Debug, Clone)]
pub struct MatOptions {
    /// The variable holding the model. By default, the first struct with
    /// `S`, `rxns` and `mets` fields.
    pub variable: Option<String>,
    /// Rewrite metabolite ids with a compartment in brackets, `atp[c]`, as
    /// `atp_c` (default true). Where that would give two metabolites the
    /// same id, both keep their ids, with a warning.
    pub rewrite_met_ids: bool,
}

impl Default for MatOptions {
    fn default() -> Self {
        MatOptions { variable: None, rewrite_met_ids: true }
    }
}

/// A model and the problems found reading it.
#[derive(Debug)]
pub struct MatRead {
    pub model: Model,
    pub warnings: Vec<String>,
}

fn mat_error(e: impl std::fmt::Display) -> Error {
    Error::Mat(e.to_string())
}

// Data types of elements.
const MI_INT8: u32 = 1;
const MI_UINT8: u32 = 2;
const MI_INT16: u32 = 3;
const MI_UINT16: u32 = 4;
const MI_INT32: u32 = 5;
const MI_UINT32: u32 = 6;
const MI_SINGLE: u32 = 7;
const MI_DOUBLE: u32 = 9;
const MI_INT64: u32 = 12;
const MI_UINT64: u32 = 13;
const MI_MATRIX: u32 = 14;
const MI_COMPRESSED: u32 = 15;
const MI_UTF8: u32 = 16;
const MI_UTF16: u32 = 17;
const MI_UTF32: u32 = 18;

// Array classes.
const CELL: u8 = 1;
const STRUCT: u8 = 2;
const OBJECT: u8 = 3;
const CHAR: u8 = 4;
const SPARSE: u8 = 5;
const DOUBLE: u8 = 6;
const INT32: u8 = 12;

/// A MATLAB array. Numbers are converted to `f64` (the real part only), and
/// classes other than numeric, logical, char, cell, struct and sparse are
/// [`Value::Other`].
#[derive(Debug, Clone)]
enum Value {
    Numeric {
        dims: Vec<usize>,
        data: Vec<f64>,
    },
    /// Code units in MATLAB's column-major order; UTF-16 units if `utf16`,
    /// else code points.
    Char {
        dims: Vec<usize>,
        units: Vec<u32>,
        utf16: bool,
    },
    Cell {
        items: Vec<Value>,
    },
    /// The first element's fields.
    Struct {
        fields: Vec<(String, Value)>,
    },
    Sparse {
        rows: usize,
        cols: usize,
        ir: Vec<usize>,
        jc: Vec<usize>,
        data: Vec<f64>,
    },
    Other,
}

// ---------------------------------------------------------------------------
// Reading the file format

const HDF5_SIGNATURE: &[u8] = b"\x89HDF\r\n\x1a\n";

fn u32_from(bytes: &[u8], big: bool) -> u32 {
    let b: [u8; 4] = bytes[..4].try_into().unwrap();
    if big { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) }
}

struct Reader<'a> {
    buf: &'a [u8],
    pos: usize,
    big: bool,
}

impl<'a> Reader<'a> {
    /// The next element's type and data, or `None` at the end.
    fn element(&mut self) -> Result<Option<(u32, &'a [u8])>, Error> {
        if self.buf.len().saturating_sub(self.pos) < 8 {
            return Ok(None);
        }
        let first = u32_from(&self.buf[self.pos..], self.big);
        if first >> 16 != 0 {
            // small data element: type and size in 4 bytes, data in the next 4
            let n = (first >> 16) as usize;
            if n > 4 {
                return Err(mat_error("corrupt small data element"));
            }
            let data = &self.buf[self.pos + 4..self.pos + 4 + n];
            self.pos += 8;
            return Ok(Some((first & 0xffff, data)));
        }
        let n = u32_from(&self.buf[self.pos + 4..], self.big) as usize;
        let start = self.pos + 8;
        let end = start.checked_add(n).filter(|&e| e <= self.buf.len()).ok_or_else(|| mat_error("the file is truncated"))?;
        // elements are padded to 8 bytes, except compressed ones
        self.pos = if first == MI_COMPRESSED { end } else { end.next_multiple_of(8).min(self.buf.len()) };
        Ok(Some((first, &self.buf[start..end])))
    }

    fn expect(&mut self, what: &str) -> Result<(u32, &'a [u8]), Error> {
        self.element()?.ok_or_else(|| mat_error(format!("array without {what}")))
    }
}

fn numbers(ty: u32, data: &[u8], big: bool) -> Result<Vec<f64>, Error> {
    macro_rules! convert {
        ($t:ty) => {
            data.chunks_exact(size_of::<$t>())
                .map(|c| {
                    let b = c.try_into().unwrap();
                    (if big { <$t>::from_be_bytes(b) } else { <$t>::from_le_bytes(b) }) as f64
                })
                .collect()
        };
    }
    Ok(match ty {
        MI_INT8 => data.iter().map(|&b| b as i8 as f64).collect(),
        MI_UINT8 => data.iter().map(|&b| b as f64).collect(),
        MI_INT16 => convert!(i16),
        MI_UINT16 => convert!(u16),
        MI_INT32 => convert!(i32),
        MI_UINT32 => convert!(u32),
        MI_SINGLE => convert!(f32),
        MI_DOUBLE => convert!(f64),
        MI_INT64 => convert!(i64),
        MI_UINT64 => convert!(u64),
        ty => return Err(mat_error(format!("unexpected data type {ty} for numbers"))),
    })
}

fn indices(ty: u32, data: &[u8], big: bool) -> Result<Vec<usize>, Error> {
    numbers(ty, data, big)?
        .into_iter()
        .map(|x| if x >= 0.0 && x.fract() == 0.0 { Ok(x as usize) } else { Err(mat_error(format!("bad index {x}"))) })
        .collect()
}

/// The array in a `miMATRIX` element's data, and its name.
fn parse_matrix(data: &[u8], big: bool, depth: usize) -> Result<(String, Value), Error> {
    if depth > 64 {
        return Err(mat_error("MAT arrays nested more than 64 levels"));
    }
    if data.is_empty() {
        return Ok((String::new(), Value::Numeric { dims: vec![0, 0], data: Vec::new() }));
    }
    let mut r = Reader { buf: data, pos: 0, big };
    let (_, flags) = r.expect("array flags")?;
    if flags.len() < 4 {
        return Err(mat_error("bad array flags"));
    }
    let word = u32_from(flags, big);
    let class = (word & 0xff) as u8;
    if !(1..=15).contains(&class) {
        // function handles, MATLAB objects (string, table) and the like
        return Ok((String::new(), Value::Other));
    }
    let (ty, dims) = r.expect("dimensions")?;
    let dims = indices(ty, dims, big)?;
    let (_, name) = r.expect("a name")?;
    let name = String::from_utf8_lossy(name).into_owned();
    let count = dims.iter().try_fold(1usize, |a, &d| a.checked_mul(d)).ok_or_else(|| mat_error("array too large"))?;
    let matrix = |r: &mut Reader| -> Result<Value, Error> {
        match r.expect("an element")? {
            (MI_MATRIX, d) => Ok(parse_matrix(d, big, depth + 1)?.1),
            (ty, _) => Err(mat_error(format!("expected an array, found data type {ty}"))),
        }
    };
    let value = match class {
        CELL => {
            let items = (0..count).map(|_| matrix(&mut r)).collect::<Result<_, _>>()?;
            Value::Cell { items }
        }
        STRUCT | OBJECT => {
            if class == OBJECT {
                r.expect("a class name")?;
            }
            let (ty, len) = r.expect("field name length")?;
            let len = numbers(ty, len, big)?.first().copied().unwrap_or(0.0) as usize;
            let (_, names) = r.expect("field names")?;
            let names: Vec<String> = if len == 0 {
                Vec::new()
            } else {
                names
                    .chunks(len)
                    .map(|c| String::from_utf8_lossy(&c[..c.iter().position(|&b| b == 0).unwrap_or(c.len())]).into_owned())
                    .collect()
            };
            let mut fields = Vec::with_capacity(names.len());
            if count > 0 {
                for name in names {
                    fields.push((name, matrix(&mut r)?));
                }
            }
            // the other elements of a struct array are skipped
            Value::Struct { fields }
        }
        CHAR => {
            let (ty, d) = r.element()?.unwrap_or((MI_UINT16, &[][..]));
            let (units, utf16) = match ty {
                MI_UTF8 => (String::from_utf8_lossy(d).chars().map(u32::from).collect(), false),
                MI_UTF16 | MI_UINT16 | MI_INT16 => (numbers(MI_UINT16, d, big)?.into_iter().map(|x| x as u32).collect(), true),
                MI_UTF32 | MI_UINT32 | MI_INT32 => (numbers(MI_UINT32, d, big)?.into_iter().map(|x| x as u32).collect(), false),
                MI_UINT8 | MI_INT8 => (d.iter().map(|&b| u32::from(b)).collect(), false),
                ty => return Err(mat_error(format!("unexpected data type {ty} for text"))),
            };
            Value::Char { dims, units, utf16 }
        }
        SPARSE => {
            let (ty, ir) = r.expect("row indices")?;
            let ir = indices(ty, ir, big)?;
            let (ty, jc) = r.expect("column indices")?;
            let jc = indices(ty, jc, big)?;
            let data = match r.element()? {
                Some((ty, d)) => numbers(ty, d, big)?,
                None => vec![1.0; ir.len()], // logical
            };
            let (rows, cols) = (dims.first().copied().unwrap_or(0), dims.get(1).copied().unwrap_or(0));
            let nnz = jc.get(cols).copied().ok_or_else(|| mat_error("bad sparse matrix"))?;
            if jc.windows(2).any(|w| w[0] > w[1]) || nnz > ir.len() || nnz > data.len() || ir[..nnz].iter().any(|&i| i >= rows) {
                return Err(mat_error("bad sparse matrix"));
            }
            Value::Sparse { rows, cols, ir, jc, data }
        }
        _ => {
            let (ty, d) = r.element()?.unwrap_or((MI_DOUBLE, &[][..]));
            let data = numbers(ty, d, big)?;
            if data.len() != count {
                return Err(mat_error(format!("array {name:?} has {} numbers for dimensions {dims:?}", data.len())));
            }
            Value::Numeric { dims, data }
        }
    };
    Ok((name, value))
}

// A Read adapter can report EOF before zlib has verified the checksum.
// Require StreamEnd and share one expansion budget across all variables.
fn decompress(data: &[u8], remaining: &mut usize) -> Result<Vec<u8>, Error> {
    let mut z = Decompress::new(true);
    let mut out = Vec::new();
    let mut buf = [0; 16384];
    loop {
        let (start, written) = (z.total_in(), z.total_out());
        let status = z.decompress(&data[start as usize..], &mut buf, FlushDecompress::None).map_err(mat_error)?;
        let n = (z.total_out() - written) as usize;
        *remaining = remaining.checked_sub(n).ok_or_else(|| mat_error("compressed MAT data exceeds 512 MiB"))?;
        out.extend_from_slice(&buf[..n]);
        if status == Status::StreamEnd {
            return Ok(out);
        }
        if n == 0 && start == z.total_in() {
            return Err(mat_error("truncated compressed MAT data"));
        }
    }
}

/// The variables of a MAT-file.
fn variables(bytes: &[u8]) -> Result<Vec<(String, Value)>, Error> {
    let v73 = || mat_error("MAT-file v7.3/HDF5 isn't supported; re-save with -v7, e.g. save(file, 'model', '-v7')");
    if bytes.starts_with(HDF5_SIGNATURE) || bytes.get(512..520) == Some(HDF5_SIGNATURE) {
        return Err(v73());
    }
    if bytes.len() < 128 || !bytes.starts_with(b"MATLAB") {
        return Err(mat_error("not a MAT-file (or a MAT v4 file, which isn't supported)"));
    }
    let big = match &bytes[126..128] {
        b"IM" => false,
        b"MI" => true,
        _ => return Err(mat_error("not a MAT-file: bad endian indicator")),
    };
    let version = u16::from_le_bytes([bytes[124], bytes[125]]);
    let version = if big { version.swap_bytes() } else { version };
    if bytes.starts_with(b"MATLAB 7.3") || version == 0x0200 {
        return Err(v73());
    }
    let mut remaining = super::MAX_EXPANDED;
    let mut vars = Vec::new();
    let mut r = Reader { buf: bytes, pos: 128, big };
    while let Some((ty, data)) = r.element()? {
        match ty {
            MI_MATRIX => vars.push(parse_matrix(data, big, 0)?),
            MI_COMPRESSED => {
                let inner = decompress(data, &mut remaining)?;
                let mut ir = Reader { buf: &inner, pos: 0, big };
                if let Some((MI_MATRIX, d)) = ir.element()? {
                    vars.push(parse_matrix(d, big, 0)?);
                }
            }
            _ => {}
        }
    }
    Ok(vars)
}

// ---------------------------------------------------------------------------
// Values as COBRA data

fn decode(units: impl Iterator<Item = u32>, utf16: bool) -> String {
    if utf16 {
        char::decode_utf16(units.map(|u| u as u16)).map(|c| c.unwrap_or(char::REPLACEMENT_CHARACTER)).collect()
    } else {
        units.map(|u| char::from_u32(u).unwrap_or(char::REPLACEMENT_CHARACTER)).collect()
    }
}

fn number_text(x: f64) -> String {
    if x.is_nan() {
        String::new()
    } else if x.fract() == 0.0 && x.abs() < 1e15 {
        format!("{}", x as i64)
    } else {
        x.to_string()
    }
}

impl Value {
    /// The rows of a char matrix, without the padding of shorter rows.
    fn rows(dims: &[usize], units: &[u32], utf16: bool) -> Vec<String> {
        let r = dims.first().copied().unwrap_or(0);
        if units.is_empty() || r == 0 {
            return Vec::new();
        }
        if r == 1 || !units.len().is_multiple_of(r) {
            return vec![decode(units.iter().copied(), utf16)];
        }
        let cols = units.len() / r;
        let pad = |c: char| c == ' ' || c == '\0';
        (0..r).map(|i| decode((0..cols).map(|k| units[i + k * r]), utf16).trim_end_matches(pad).to_string()).collect()
    }

    /// The value as one string: a char array's text, a cell's first
    /// nonempty text, or a number.
    fn text(&self) -> String {
        match self {
            Value::Char { dims, units, utf16 } => Value::rows(dims, units, *utf16).join(" "),
            Value::Cell { items } => items.iter().map(Value::text).find(|t| !t.is_empty()).unwrap_or_default(),
            Value::Numeric { data, .. } if data.len() == 1 => number_text(data[0]),
            _ => String::new(),
        }
    }

    /// The value as a list of strings: a cell's items, or a char matrix's rows.
    fn texts(&self) -> Option<Vec<String>> {
        match self {
            Value::Cell { items } => Some(items.iter().map(Value::text).collect()),
            Value::Char { dims, units, utf16 } => Some(Value::rows(dims, units, *utf16)),
            Value::Numeric { data, .. } => Some(data.iter().copied().map(number_text).collect()),
            _ => None,
        }
    }

    /// All characters of a char array, as in `csense`.
    fn chars(&self) -> Option<Vec<char>> {
        match self {
            Value::Char { units, utf16, .. } => Some(decode(units.iter().copied(), *utf16).chars().collect()),
            Value::Cell { items } => Some(items.iter().map(|v| v.text().chars().next().unwrap_or(' ')).collect()),
            _ => None,
        }
    }

    fn numbers(&self) -> Result<Option<Vec<f64>>, Error> {
        match self {
            Value::Numeric { data, .. } => Ok(Some(data.clone())),
            Value::Sparse { rows, cols, .. } => {
                let mut dense = vec![0.0; rows * cols];
                for (j, column) in self.columns(*rows, *cols).map_err(mat_error)?.into_iter().enumerate() {
                    for (i, (first, rest)) in crate::model::grouped(&column) {
                        // A single infinity can be a valid bound. Reject overflow
                        // in a sum rather than treating the field as absent.
                        dense[i + j * rows] = if rest.is_empty() {
                            first
                        } else {
                            feasible::sum_coefficients(std::iter::once(first).chain(rest))
                                .map_err(|_| mat_error("non-finite sparse coefficient sum"))?
                        };
                    }
                }
                Ok(Some(dense))
            }
            _ => Ok(None),
        }
    }

    fn is_empty(&self) -> bool {
        match self {
            Value::Numeric { data, .. } => data.is_empty(),
            Value::Char { units, .. } => units.is_empty(),
            Value::Cell { items } => items.is_empty(),
            Value::Struct { .. } | Value::Other => false,
            Value::Sparse { rows, cols, .. } => rows * cols == 0,
        }
    }

    /// The nonzeros of each column of a `rows` × `cols` matrix.
    fn columns(&self, rows: usize, cols: usize) -> Result<Vec<Vec<(usize, f64)>>, String> {
        match self {
            Value::Sparse { rows: r, cols: c, ir, jc, data } if (*r, *c) == (rows, cols) => {
                Ok((0..cols).map(|j| (jc[j]..jc[j + 1]).map(|k| (ir[k], data[k])).filter(|&(_, x)| x != 0.0).collect()).collect())
            }
            Value::Sparse { rows: r, cols: c, .. } => Err(format!("is {r} × {c}, expected {rows} × {cols}")),
            Value::Numeric { dims, data } if data.len() == rows * cols && (dims.first() == Some(&rows) || data.is_empty()) => {
                Ok((0..cols).map(|j| (0..rows).map(|i| (i, data[i + j * rows])).filter(|&(_, x)| x != 0.0).collect()).collect())
            }
            Value::Numeric { dims, .. } => Err(format!("is {dims:?}, expected {rows} × {cols}")),
            _ => Err("isn't a matrix".into()),
        }
    }
}

/// A struct's fields, by name.
struct Fields<'a> {
    fields: &'a [(String, Value)],
    warnings: Vec<String>,
}

impl<'a> Fields<'a> {
    fn get(&self, name: &str) -> Option<&'a Value> {
        self.fields.iter().find(|(n, _)| n == name).map(|(_, v)| v).filter(|v| !v.is_empty())
    }

    fn required(&self, name: &str) -> Result<&'a Value, Error> {
        self.get(name).ok_or_else(|| mat_error(format!("the model has no {name} field")))
    }

    /// A list of `len` strings; a field of another length is ignored with a
    /// warning.
    fn texts(&mut self, name: &str, len: usize) -> Option<Vec<String>> {
        let texts = self.get(name)?.texts();
        match texts {
            Some(t) if t.len() == len => Some(t),
            Some(t) => {
                self.warnings.push(format!("{name} ignored: it has {} entries, expected {len}", t.len()));
                None
            }
            None => {
                self.warnings.push(format!("{name} ignored: it isn't text"));
                None
            }
        }
    }

    fn numeric_field(&self, name: &str) -> Result<Option<Vec<f64>>, Error> {
        match self.get(name) {
            Some(field) => field.numbers(),
            None => Ok(None),
        }
    }

    fn numbers(&mut self, name: &str, len: usize) -> Result<Option<Vec<f64>>, Error> {
        let Some(field) = self.get(name) else { return Ok(None) };
        Ok(match field.numbers()? {
            Some(x) if x.len() == len => Some(x),
            Some(x) => {
                self.warnings.push(format!("{name} ignored: it has {} entries, expected {len}", x.len()));
                None
            }
            None => {
                self.warnings.push(format!("{name} ignored: it isn't numeric"));
                None
            }
        })
    }

    fn required_numbers(&self, name: &str, len: usize) -> Result<Vec<f64>, Error> {
        let x = self.required(name)?.numbers()?.ok_or_else(|| mat_error(format!("{name} isn't numeric")))?;
        if x.len() != len {
            return Err(mat_error(format!("{name} has {} entries, expected {len}", x.len())));
        }
        Ok(x)
    }

    fn text(&self, name: &str) -> Option<String> {
        self.get(name).map(Value::text).filter(|t| !t.is_empty())
    }
}

/// How an annotation field's values are written.
#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Plain,
    /// Split at spaces, commas and `or`, as in `1.1.1.1 or 1.1.1.2`.
    Ec,
    /// Numbers get this prefix.
    Prefixed(&'static str),
}

/// COBRA Toolbox annotation fields and their identifiers.org namespaces
/// (cobrapy's table). The first field for a namespace is the one written.
const MET_ANNOTATIONS: &[(&str, &str, Kind)] = &[
    ("metHMDBID", "hmdb", Kind::Plain),
    ("metInChIString", "inchi", Kind::Plain),
    ("metInChIKey", "inchikey", Kind::Plain),
    ("metKEGGID", "kegg.compound", Kind::Plain),
    ("metKEGGGlycanID", "kegg.glycan", Kind::Plain),
    ("metKEGGDrugID", "kegg.drug", Kind::Plain),
    ("metPubChemID", "pubchem.compound", Kind::Plain),
    ("metPubChemSubstance", "pubchem.substance", Kind::Plain),
    ("metCHEBIID", "chebi", Kind::Prefixed("CHEBI:")),
    ("metMetaNetXID", "metanetx.chemical", Kind::Plain),
    ("metSEEDID", "seed.compound", Kind::Plain),
    ("metBiGGID", "bigg.metabolite", Kind::Plain),
    ("metBioCycID", "biocyc", Kind::Plain),
    ("metEnviPathID", "envipath", Kind::Plain),
    ("metLIPIDMAPSID", "lipidmaps", Kind::Plain),
    ("metReactomeID", "reactome", Kind::Plain),
    ("metSABIORKID", "sabiork.compound", Kind::Plain),
    ("metSLMID", "slm", Kind::Plain),
    ("metUniPathway", "unipathway.compound", Kind::Plain),
    ("metCasNumber", "cas", Kind::Plain),
    ("metSBOTerms", "sbo", Kind::Prefixed("SBO:")),
    ("metHMDB", "hmdb", Kind::Plain),
];

const RXN_ANNOTATIONS: &[(&str, &str, Kind)] = &[
    ("rxnECNumbers", "ec-code", Kind::Ec),
    ("rxnKEGGID", "kegg.reaction", Kind::Plain),
    ("rxnKEGGPathways", "kegg.pathway", Kind::Plain),
    ("rxnMetaNetXID", "metanetx.reaction", Kind::Plain),
    ("rxnSEEDID", "seed.reaction", Kind::Plain),
    ("rxnBiGGID", "bigg.reaction", Kind::Plain),
    ("rxnBioCycID", "biocyc", Kind::Plain),
    ("rxnRheaID", "rhea", Kind::Plain),
    ("rxnReactomeID", "reactome", Kind::Plain),
    ("rxnSABIORKID", "sabiork.reaction", Kind::Plain),
    ("rxnBRENDAID", "brenda", Kind::Plain),
    ("rxnSBOTerms", "sbo", Kind::Prefixed("SBO:")),
    ("ecNumbers", "ec-code", Kind::Ec),
];

const GENE_ANNOTATIONS: &[(&str, &str, Kind)] = &[
    ("geneEntrezID", "ncbigene", Kind::Plain),
    ("geneRefSeqID", "refseq", Kind::Plain),
    ("geneUniprotID", "uniprot", Kind::Plain),
    ("geneEcoGeneID", "ecogene", Kind::Plain),
    ("geneKEGGID", "kegg.gene", Kind::Plain),
    ("geneHPRDID", "hprd", Kind::Plain),
    ("geneASAPID", "asap", Kind::Plain),
    ("geneCCDSID", "ccds", Kind::Plain),
    ("geneNCBIProteinID", "ncbiprotein", Kind::Plain),
];

fn split_annotation(value: &str, kind: Kind) -> Vec<String> {
    match kind {
        Kind::Plain => value.split(", ").map(str::trim).filter(|s| !s.is_empty()).map(String::from).collect(),
        Kind::Ec => value
            .split(|c: char| c == ',' || c == ';' || c == '|' || c.is_whitespace())
            .filter(|s| !s.is_empty() && *s != "or" && *s != "and")
            .map(String::from)
            .collect(),
        Kind::Prefixed(prefix) => value
            .split(", ")
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| if s.bytes().all(|b| b.is_ascii_digit()) { format!("{prefix}{s}") } else { s.to_string() })
            .collect(),
    }
}

/// The annotations of `len` entities from the fields in `table`.
fn read_annotations(fields: &mut Fields, table: &[(&str, &str, Kind)], len: usize) -> Vec<Annotation> {
    let mut out = vec![Annotation::new(); len];
    let names: Vec<String> = fields.fields.iter().map(|(n, _)| n.clone()).collect();
    for name in names {
        let Some(&(_, namespace, kind)) = table.iter().find(|(f, _, _)| f.eq_ignore_ascii_case(&name)) else {
            continue;
        };
        let Some(values) = fields.texts(&name, len) else {
            continue;
        };
        for (a, v) in out.iter_mut().zip(values) {
            for x in split_annotation(&v, kind) {
                let list = a.entry(namespace.to_string()).or_default();
                if !list.contains(&x) {
                    list.push(x);
                }
            }
        }
    }
    out
}

/// `atp[c]` as `("atp", "c")`; with `parens`, `atp(c)` too.
fn bracketed(id: &str, parens: bool) -> Option<(&str, &str)> {
    let (open, close) = match id.chars().last()? {
        ']' => ('[', ']'),
        ')' if parens => ('(', ')'),
        _ => return None,
    };
    let start = id.rfind(open)?;
    let comp = &id[start + 1..id.len() - close.len_utf8()];
    (start > 0 && !comp.is_empty() && comp.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')).then(|| (&id[..start], comp))
}

/// A metabolite's compartment from its id: `atp[c]`, `atp(c)` or `atp_c`.
fn compartment_from_id(id: &str) -> Option<&str> {
    if let Some((_, comp)) = bracketed(id, true) {
        return Some(comp);
    }
    let id = id.strip_suffix("_boundary").unwrap_or(id);
    let (_, comp) = id.rsplit_once('_')?;
    (!comp.is_empty() && comp.chars().all(|c| c.is_ascii_alphabetic())).then_some(comp)
}

/// Rewrites a `rules` entry, `x(1) | (x(2) & x(3))`, with gene ids.
fn rule_from_indices(rule: &str, genes: &[String]) -> Result<String, String> {
    let mut out = String::with_capacity(rule.len() * 2);
    let mut rest = rule;
    while let Some(c) = rest.chars().next() {
        if let Some(after) = rest.strip_prefix("x(") {
            let digits = after.bytes().take_while(u8::is_ascii_digit).count();
            if digits > 0 && after[digits..].starts_with(')') {
                let i: usize = after[..digits].parse().map_err(|_| format!("bad gene index in {rule:?}"))?;
                let gene = i.checked_sub(1).and_then(|i| genes.get(i)).ok_or_else(|| format!("gene x({i}) out of range"))?;
                out.push_str(gene);
                rest = &after[digits + 1..];
                continue;
            }
        }
        match c {
            '&' => out.push_str(" and "),
            '|' => out.push_str(" or "),
            c => out.push(c),
        }
        rest = &rest[c.len_utf8()..];
    }
    Ok(out.split_whitespace().collect::<Vec<_>>().join(" "))
}

/// Reads a COBRA Toolbox model with the default [`MatOptions`].
pub fn parse(bytes: &[u8]) -> Result<Model, Error> {
    parse_with(bytes, &MatOptions::default()).map(|r| r.model)
}

/// Reads a COBRA Toolbox model, returning the problems found as warnings.
pub fn parse_with(bytes: &[u8], options: &MatOptions) -> Result<MatRead, Error> {
    let vars = variables(bytes)?;
    let has_model = |f: &[(String, Value)]| ["S", "rxns", "mets"].iter().all(|n| f.iter().any(|(m, _)| m == n));
    let (var, fields): (Option<&str>, &[(String, Value)]) = match &options.variable {
        Some(name) => match vars.iter().find(|(n, _)| n == name) {
            Some((n, Value::Struct { fields })) => (Some(n.as_str()), fields),
            Some(_) => return Err(mat_error(format!("variable {name} isn't a struct"))),
            None => return Err(mat_error(format!("no variable {name}"))),
        },
        None => match vars.iter().find_map(|(n, v)| match v {
            Value::Struct { fields } if has_model(fields) => Some((n.as_str(), fields.as_slice())),
            _ => None,
        }) {
            Some((n, f)) => (Some(n), f),
            None if has_model(&vars) => (None, &vars),
            None => return Err(mat_error("no COBRA model (a struct with S, rxns and mets fields) in the file")),
        },
    };
    let mut f = Fields { fields, warnings: Vec::new() };
    let model = build(&mut f, var, options)?;
    model.validate()?;
    Ok(MatRead { model, warnings: f.warnings })
}

fn build(f: &mut Fields, var: Option<&str>, options: &MatOptions) -> Result<Model, Error> {
    let text_list = |name: &str| -> Result<Vec<String>, Error> {
        f.required(name)?.texts().ok_or_else(|| mat_error(format!("{name} isn't a list of text")))
    };
    let rxn_ids = text_list("rxns")?;
    let raw_met_ids = text_list("mets")?;
    let (n, m) = (rxn_ids.len(), raw_met_ids.len());
    let columns = f.required("S")?.columns(m, n).map_err(|e| mat_error(format!("S {e}")))?;
    let lb = f.required_numbers("lb", n)?;
    let ub = f.required_numbers("ub", n)?;

    let description = f.text("description");
    let id = f.text("modelID").or(var.map(String::from)).or(description.clone()).unwrap_or_default();
    let mut model = Model::new(id);
    model.name = f.text("modelName").or(description.filter(|d| *d != model.id)).unwrap_or_default();

    // metabolite ids
    let met_ids = if options.rewrite_met_ids {
        let ids = super::clean_ids(
            raw_met_ids.iter().map(String::as_str),
            |id| bracketed(id, false).map_or_else(|| id.to_owned(), |(base, comp)| format!("{base}_{comp}")),
            &mut f.warnings,
        );
        raw_met_ids.iter().map(|id| ids[id.as_str()].clone()).collect()
    } else {
        raw_met_ids.clone()
    };

    // compartments
    let comps = f.get("comps").and_then(Value::texts);
    let met_comps = if comps.is_some() { f.numbers("metComps", m)? } else { None };
    let comps = comps.unwrap_or_default();
    let comp_names = f.texts("compNames", comps.len()).unwrap_or_else(|| vec![String::new(); comps.len()]);
    model.compartments =
        comps.iter().zip(&comp_names).map(|(id, name)| Compartment { id: id.clone(), name: name.clone() }).collect();
    let mut known: HashSet<_> = comps.iter().cloned().collect();
    let mut met_compartment = Vec::with_capacity(m);
    for (i, raw) in raw_met_ids.iter().enumerate() {
        let comp = match &met_comps {
            Some(mc) => match comps.get((mc[i] as usize).wrapping_sub(1)) {
                Some(c) => c.clone(),
                None => {
                    f.warnings.push(format!("metabolite {raw}: metComps {} out of range", mc[i]));
                    String::new()
                }
            },
            None => compartment_from_id(raw).unwrap_or_default().to_string(),
        };
        if !comp.is_empty() && !known.contains(&comp) {
            known.insert(comp.clone());
            model.compartments.push(Compartment { id: comp.clone(), name: String::new() });
        }
        met_compartment.push(comp);
    }

    // metabolites
    let names = f.texts("metNames", m);
    let formulas = f.texts("metFormulas", m);
    let charges = if f.get("metCharges").is_some() { f.numbers("metCharges", m)? } else { f.numbers("metCharge", m)? };
    let annotations = read_annotations(f, MET_ANNOTATIONS, m);
    for (i, (id, annotation)) in met_ids.into_iter().zip(annotations).enumerate() {
        model.add_metabolite(Metabolite {
            charge: charges.as_ref().map(|x| x[i]).filter(|x| !x.is_nan()).map(|c| super::charge(&id, c)).transpose()?,
            id,
            name: names.as_ref().map(|x| x[i].clone()).unwrap_or_default(),
            compartment: std::mem::take(&mut met_compartment[i]),
            formula: formulas.as_ref().map(|x| x[i].clone()).filter(|x| !x.is_empty()),
            annotation,
            notes: Default::default(),
        })?;
    }

    // genes
    let genes = f.get("genes").and_then(Value::texts).unwrap_or_default();
    let gene_names = f.texts("geneNames", genes.len());
    let annotations = read_annotations(f, GENE_ANNOTATIONS, genes.len());
    for (i, (id, annotation)) in genes.iter().zip(annotations).enumerate() {
        if model.gene_index(id).is_some() {
            f.warnings.push(format!("gene {id} listed twice"));
            continue;
        }
        let name = gene_names.as_ref().map(|x| x[i].clone()).unwrap_or_default();
        model.add_gene(Gene { id: id.clone(), name, annotation, notes: Default::default() })?;
    }

    // reactions
    let names = f.texts("rxnNames", n);
    let subsystems = f.texts("subSystems", n);
    // grRules, unless it is all empty and rules isn't
    let rules: Option<Vec<String>> = match f.texts("grRules", n) {
        Some(r) if r.iter().any(|x| !x.is_empty()) || f.get("rules").is_none() => Some(r),
        _ => f.texts("rules", n).map(|rules| {
            rules
                .iter()
                .map(|r| {
                    rule_from_indices(r, &genes).unwrap_or_else(|e| {
                        f.warnings.push(format!("rules: {e}"));
                        String::new()
                    })
                })
                .collect()
        }),
    };
    let c = match f.numbers("c", n)? {
        Some(c) => c,
        None => {
            f.warnings.push("no objective (c); it is zero".into());
            vec![0.0; n]
        }
    };
    let annotations = read_annotations(f, RXN_ANNOTATIONS, n);
    for (j, ((id, metabolites), annotation)) in rxn_ids.into_iter().zip(columns).zip(annotations).enumerate() {
        let j = model.add_reaction(Reaction {
            id,
            name: names.as_ref().map(|x| x[j].clone()).unwrap_or_default(),
            metabolites,
            lower_bound: lb[j],
            upper_bound: ub[j],
            objective_coefficient: c[j],
            gpr: None,
            subsystem: subsystems.as_ref().map(|x| x[j].clone()).unwrap_or_default(),
            annotation,
            notes: Default::default(),
        })?;
        if let Some(rule) = rules.as_ref().map(|r| r[j].as_str()).filter(|r| !r.is_empty())
            && let Err(e) = model.set_gene_rule(j, rule)
        {
            f.warnings.push(format!("reaction {}: {e}", model.reactions[j].id));
        }
    }

    // objective direction
    if let Some(sense) = f.text("osenseStr") {
        match sense.to_ascii_lowercase().as_str() {
            s if s.starts_with("max") => model.maximize = true,
            s if s.starts_with("min") => model.maximize = false,
            _ => f.warnings.push(format!("osenseStr {sense:?} isn't max or min; maximizing")),
        }
    } else if let Some(&osense) = f.numeric_field("osense")?.as_ref().and_then(|x| x.first()) {
        model.maximize = osense < 0.0;
    }

    // S v = b
    if let Some(b) = f.numbers("b", m)? {
        let nonzero = b.iter().filter(|&&x| x != 0.0).count();
        if nonzero > 0 {
            f.warnings.push(format!("b is nonzero for {nonzero} metabolites; ignored, as fluxome balances them (S v = 0)"));
        }
    }
    if let Some(csense) = f.get("csense").and_then(Value::chars) {
        let other = csense.iter().filter(|&&c| c != 'E').count();
        if other > 0 {
            f.warnings.push(format!("csense isn't 'E' for {other} metabolites; ignored, as fluxome balances them (S v = 0)"));
        }
    }

    coupling(f, &mut model)?;
    if f.get("evars").is_some() || f.numeric_field("E")?.is_some_and(|e| e.iter().any(|&x| x != 0.0)) {
        f.warnings.push("extra variables (E, evars) aren't supported; ignored".into());
    }
    Ok(model)
}

/// Coupling constraints `C v (dsense) d`.
fn coupling(f: &mut Fields, model: &mut Model) -> Result<(), Error> {
    let Some(cmat) = f.get("C") else { return Ok(()) };
    let n = model.num_reactions();
    let k = match cmat {
        Value::Sparse { rows, .. } => *rows,
        Value::Numeric { dims, .. } => dims.first().copied().unwrap_or(0),
        _ => 0,
    };
    let columns = match cmat.columns(k, n) {
        Ok(c) => c,
        Err(e) => {
            f.warnings.push(format!("coupling constraints ignored: C {e}"));
            return Ok(());
        }
    };
    let mut rows = vec![Vec::new(); k];
    for (j, column) in columns.into_iter().enumerate() {
        for (i, x) in column {
            rows[i].push((j, x));
        }
    }
    let d = f.numbers("d", k)?.unwrap_or_else(|| {
        f.warnings.push("coupling constraints: no d; taken as zero".into());
        vec![0.0; k]
    });
    let dsense = match f.get("dsense").and_then(Value::chars) {
        Some(s) if s.len() == k => s,
        _ => {
            f.warnings.push("coupling constraints: no dsense; taken as 'L' (C v <= d)".into());
            vec!['L'; k]
        }
    };
    let ids = f.texts("ctrs", k).unwrap_or_else(|| (1..=k).map(|i| format!("C{i}")).collect());
    let names = f.texts("ctrNames", k);
    let mut constraints: Vec<Constraint> = Vec::with_capacity(k);
    for (i, reactions) in rows.into_iter().enumerate() {
        let (lower_bound, upper_bound) = match dsense[i] {
            'L' => (f64::NEG_INFINITY, d[i]),
            'G' => (d[i], f64::INFINITY),
            'E' => (d[i], d[i]),
            s => {
                f.warnings.push(format!("coupling constraint {} skipped: dsense {s:?}", ids[i]));
                continue;
            }
        };
        let name = names.as_ref().map(|x| x[i].clone()).unwrap_or_default();
        let c = Constraint { id: ids[i].clone(), name, reactions, lower_bound, upper_bound };
        // `X_lower` (>=) followed by `X_upper` (<=) on the same terms, as
        // fluxome writes a range, is the constraint X
        if let Some(prev) = constraints.last_mut()
            && let Some(base) = prev.id.strip_suffix("_lower")
            && c.id.strip_suffix("_upper") == Some(base)
            && prev.upper_bound == f64::INFINITY
            && c.lower_bound == f64::NEG_INFINITY
            && prev.reactions == c.reactions
        {
            prev.id = base.to_string();
            prev.upper_bound = c.upper_bound;
            continue;
        }
        constraints.push(c);
    }
    for c in constraints {
        model.add_constraint(c)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Writing

/// An array to write.
enum Out {
    Numbers(Vec<f64>),
    /// int32, for indices such as `metComps` (cobrapy indexes with them).
    Integers(Vec<i32>),
    Text(String),
    /// Characters as a column, as in `csense`.
    CharColumn(String),
    Cell(Vec<String>),
    Struct(Vec<(&'static str, Out)>),
    Sparse {
        rows: usize,
        columns: Vec<Vec<(usize, f64)>>,
    },
}

fn size(len: usize) -> Result<u32, Error> {
    u32::try_from(len).map_err(|_| mat_error("the model is too large for a MAT-file element"))
}

/// The number of characters MATLAB sees in `s`.
fn text_len(s: &str) -> usize {
    if s.is_ascii() { s.len() } else { s.chars().count() }
}

/// Text as UTF-16 (miUINT16), MATLAB's own form; text with non-ASCII
/// characters as miUTF8, which scipy decodes right (it reads miUINT16 with
/// the system codec, and so mangles UTF-16 beyond ASCII).
fn text_element(out: &mut Vec<u8>, s: &str) -> Result<(), Error> {
    if s.is_ascii() {
        element(out, MI_UINT16, &le_bytes(s.encode_utf16(), u16::to_le_bytes))
    } else {
        element(out, MI_UTF8, s.as_bytes())
    }
}

fn element(out: &mut Vec<u8>, ty: u32, data: &[u8]) -> Result<(), Error> {
    out.extend(ty.to_le_bytes());
    out.extend(size(data.len())?.to_le_bytes());
    out.extend(data);
    out.resize(out.len().next_multiple_of(8), 0);
    Ok(())
}

fn le_bytes<T: Copy, const N: usize>(xs: impl IntoIterator<Item = T>, f: impl Fn(T) -> [u8; N]) -> Vec<u8> {
    xs.into_iter().flat_map(f).collect()
}

/// A `miMATRIX` element: flags, dimensions, name, and the array's data.
fn matrix(out: &mut Vec<u8>, name: &str, value: &Out) -> Result<(), Error> {
    let mut body = Vec::new();
    let head = |body: &mut Vec<u8>, class: u8, nzmax: usize, dims: [usize; 2]| -> Result<(), Error> {
        element(body, MI_UINT32, &le_bytes([u32::from(class), size(nzmax)?], u32::to_le_bytes))?;
        element(body, MI_INT32, &le_bytes([size(dims[0])? as i32, size(dims[1])? as i32], i32::to_le_bytes))?;
        element(body, MI_INT8, name.as_bytes())
    };
    match value {
        Out::Numbers(x) => {
            head(&mut body, DOUBLE, 0, [x.len(), 1])?;
            element(&mut body, MI_DOUBLE, &le_bytes(x.iter().copied(), f64::to_le_bytes))?;
        }
        Out::Integers(x) => {
            head(&mut body, INT32, 0, [x.len(), 1])?;
            element(&mut body, MI_INT32, &le_bytes(x.iter().copied(), i32::to_le_bytes))?;
        }
        Out::Text(s) => {
            let n = text_len(s);
            head(&mut body, CHAR, 0, if n == 0 { [0, 0] } else { [1, n] })?;
            text_element(&mut body, s)?;
        }
        Out::CharColumn(s) => {
            head(&mut body, CHAR, 0, [text_len(s), 1])?;
            text_element(&mut body, s)?;
        }
        Out::Cell(items) => {
            head(&mut body, CELL, 0, [items.len(), 1])?;
            for item in items {
                matrix(&mut body, "", &Out::Text(item.clone()))?;
            }
        }
        Out::Struct(fields) => {
            head(&mut body, STRUCT, 0, [1, 1])?;
            let len = fields.iter().map(|(n, _)| n.len() + 1).max().unwrap_or(1).max(32);
            // field name length as a small data element
            body.extend(((4 << 16) | MI_INT32).to_le_bytes());
            body.extend(size(len)?.to_le_bytes());
            let mut names = vec![0u8; len * fields.len()];
            for (k, (n, _)) in fields.iter().enumerate() {
                names[k * len..k * len + n.len()].copy_from_slice(n.as_bytes());
            }
            element(&mut body, MI_INT8, &names)?;
            for (_, v) in fields {
                matrix(&mut body, "", v)?;
            }
        }
        Out::Sparse { rows, columns } => {
            let nnz: usize = columns.iter().map(Vec::len).sum();
            head(&mut body, SPARSE, nnz, [*rows, columns.len()])?;
            let ir = columns.iter().flatten().map(|&(i, _)| size(i).map(|i| i as i32)).collect::<Result<Vec<_>, _>>()?;
            let mut jc = vec![0i32];
            for c in columns {
                jc.push(jc.last().unwrap() + size(c.len())? as i32);
            }
            element(&mut body, MI_INT32, &le_bytes(ir, i32::to_le_bytes))?;
            element(&mut body, MI_INT32, &le_bytes(jc, i32::to_le_bytes))?;
            element(&mut body, MI_DOUBLE, &le_bytes(columns.iter().flatten().map(|&(_, x)| x), f64::to_le_bytes))?;
        }
    }
    out.extend(MI_MATRIX.to_le_bytes());
    out.extend(size(body.len())?.to_le_bytes());
    out.extend(body);
    Ok(())
}

/// The model id if it is a valid MATLAB variable name, else `model`.
fn variable_name(id: &str) -> &str {
    let valid = id.len() <= 63
        && id.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
        && id.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    if valid { id } else { "model" }
}

pub(super) fn write_warnings(model: &Model, warnings: &mut Vec<String>) {
    let mut notes = model.notes.len();
    let mut unsupported = model.annotation.len();
    let mut count = |annotation: &Annotation, n: usize, table: &[(&str, &str, Kind)]| {
        notes += n;
        unsupported += annotation.keys().filter(|key| !table.iter().any(|(_, ns, _)| key == ns)).count();
    };
    for m in &model.metabolites {
        count(&m.annotation, m.notes.len(), MET_ANNOTATIONS);
    }
    for r in &model.reactions {
        count(&r.annotation, r.notes.len(), RXN_ANNOTATIONS);
    }
    for g in &model.genes {
        count(&g.annotation, g.notes.len(), GENE_ANNOTATIONS);
    }
    if notes + unsupported > 0 {
        warnings.push(format!("MAT omits metadata (note fields: {notes}, unsupported annotation fields: {unsupported})."));
    }
    if model.metabolites.iter().any(|m| m.compartment.is_empty())
        && model.metabolites.iter().any(|m| compartment_from_id(&m.id).unwrap_or_default() != m.compartment)
    {
        warnings.push("MAT omits incomplete compartment assignments. Reading by ID will change them.".into());
    }
    if model.metabolites.iter().any(|m| bracketed(&m.id, false).is_some()) {
        warnings.push("The default MAT reader may rewrite bracketed IDs. Set rewrite_met_ids to false to keep them.".into());
    }
    if !model.constraints().is_empty() {
        warnings.push("MAT retains coupling constraints, but COBRApy may ignore them.".into());
    }
}

fn annotation_fields(fields: &mut Vec<(&'static str, Out)>, annotations: &[&Annotation], table: &[(&'static str, &str, Kind)]) {
    let mut written: Vec<&str> = Vec::new();
    for &(field, namespace, kind) in table {
        if written.contains(&namespace) || !annotations.iter().any(|a| a.contains_key(namespace)) {
            continue;
        }
        written.push(namespace);
        let sep = if kind == Kind::Ec { " or " } else { ", " };
        let values = annotations.iter().map(|a| a.get(namespace).map(|v| v.join(sep)).unwrap_or_default()).collect();
        fields.push((field, Out::Cell(values)));
    }
}

/// The model as a struct of COBRA Toolbox fields.
fn to_struct(model: &Model) -> Out {
    let mets = &model.metabolites;
    let rxns = &model.reactions;
    let mut fields: Vec<(&'static str, Out)> = Vec::new();
    let cell = |f: &dyn Fn(usize) -> String, n: usize| Out::Cell((0..n).map(f).collect());

    fields.push(("mets", cell(&|i| mets[i].id.clone(), mets.len())));
    fields.push(("metNames", cell(&|i| mets[i].name.clone(), mets.len())));
    fields.push(("metFormulas", cell(&|i| mets[i].formula.clone().unwrap_or_default(), mets.len())));
    fields.push(("metCharges", Out::Numbers(mets.iter().map(|m| m.charge.map_or(f64::NAN, f64::from)).collect())));
    // Keep declared order, then append missing compartments in first-use order.
    let mut ids = Vec::new();
    let mut names = Vec::new();
    let mut indices = HashMap::new();
    for c in &model.compartments {
        ids.push(c.id.clone());
        names.push(c.name.clone());
        indices.entry(c.id.as_str()).or_insert(ids.len() as i32);
    }
    for m in mets {
        if !m.compartment.is_empty() {
            indices.entry(m.compartment.as_str()).or_insert_with(|| {
                ids.push(m.compartment.clone());
                names.push(String::new());
                ids.len() as i32
            });
        }
    }
    if !ids.is_empty() {
        fields.push(("comps", Out::Cell(ids)));
        fields.push(("compNames", Out::Cell(names)));
        if mets.iter().all(|m| !m.compartment.is_empty()) {
            let values = mets.iter().map(|m| indices[m.compartment.as_str()]).collect();
            fields.push(("metComps", Out::Integers(values)));
        }
    }
    annotation_fields(&mut fields, &mets.iter().map(|m| &m.annotation).collect::<Vec<_>>(), MET_ANNOTATIONS);

    let genes = &model.genes;
    fields.push(("genes", cell(&|i| genes[i].id.clone(), genes.len())));
    if genes.iter().any(|g| !g.name.is_empty()) {
        fields.push(("geneNames", cell(&|i| genes[i].name.clone(), genes.len())));
    }
    annotation_fields(&mut fields, &genes.iter().map(|g| &g.annotation).collect::<Vec<_>>(), GENE_ANNOTATIONS);

    fields.push(("rxns", cell(&|j| rxns[j].id.clone(), rxns.len())));
    fields.push(("rxnNames", cell(&|j| rxns[j].name.clone(), rxns.len())));
    fields.push(("grRules", cell(&|j| model.gene_rule(j), rxns.len())));
    let rule = |j: usize| {
        rxns[j].gpr.as_ref().map_or_else(String::new, |g| {
            g.to_string_with(&|i| format!("x({})", i + 1)).replace(" and ", " & ").replace(" or ", " | ")
        })
    };
    fields.push(("rules", cell(&rule, rxns.len())));
    fields.push(("subSystems", cell(&|j| rxns[j].subsystem.clone(), rxns.len())));
    annotation_fields(&mut fields, &rxns.iter().map(|r| &r.annotation).collect::<Vec<_>>(), RXN_ANNOTATIONS);

    let column = |r: &Reaction| {
        let mut c = r.metabolites.clone();
        c.sort_by_key(|&(i, _)| i);
        c
    };
    fields.push(("S", Out::Sparse { rows: mets.len(), columns: rxns.iter().map(column).collect() }));
    fields.push(("lb", Out::Numbers(rxns.iter().map(|r| r.lower_bound).collect())));
    fields.push(("ub", Out::Numbers(rxns.iter().map(|r| r.upper_bound).collect())));
    fields.push(("b", Out::Numbers(vec![0.0; mets.len()])));
    fields.push(("csense", Out::CharColumn("E".repeat(mets.len()))));
    fields.push(("c", Out::Numbers(rxns.iter().map(|r| r.objective_coefficient).collect())));
    fields.push(("osenseStr", Out::Text(if model.maximize { "max" } else { "min" }.into())));

    if !model.constraints.is_empty() {
        let cs = &model.constraints;
        let mut columns = vec![Vec::new(); rxns.len()];
        let mut d = Vec::new();
        let mut dsense = String::new();
        let mut ids = Vec::new();
        let mut names = Vec::new();
        // a range constraint becomes two rows, `id_lower` and `id_upper`
        for c in cs {
            let mut row = |id: String, rhs: f64, sense: char| {
                for &(j, a) in &c.reactions {
                    columns[j].push((d.len(), a));
                }
                d.push(rhs);
                dsense.push(sense);
                ids.push(id);
                names.push(c.name.clone());
            };
            let (lo, up) = (c.lower_bound, c.upper_bound);
            if lo == up {
                row(c.id.clone(), lo, 'E');
            } else if lo.is_finite() && up.is_finite() {
                row(format!("{}_lower", c.id), lo, 'G');
                row(format!("{}_upper", c.id), up, 'L');
            } else if up.is_finite() {
                row(c.id.clone(), up, 'L');
            } else if lo.is_finite() {
                row(c.id.clone(), lo, 'G');
            } else {
                row(c.id.clone(), f64::INFINITY, 'L');
            }
        }
        fields.push(("C", Out::Sparse { rows: d.len(), columns }));
        fields.push(("d", Out::Numbers(d)));
        fields.push(("dsense", Out::CharColumn(dsense)));
        fields.push(("ctrs", Out::Cell(ids)));
        fields.push(("ctrNames", Out::Cell(names)));
    }

    fields.push(("modelID", Out::Text(model.id.clone())));
    if !model.name.is_empty() {
        fields.push(("modelName", Out::Text(model.name.clone())));
    }
    let description = if model.name.is_empty() { &model.id } else { &model.name };
    fields.push(("description", Out::Text(description.clone())));
    Out::Struct(fields)
}

fn write(model: &Model, compress: bool) -> Result<Vec<u8>, Error> {
    model.validate()?;
    if model.reactions.is_empty() || model.metabolites.is_empty() {
        return Err(mat_error("MAT export requires at least one reaction and one metabolite"));
    }
    let mut out = format!("MATLAB 5.0 MAT-file, written by fluxome {}", env!("CARGO_PKG_VERSION")).into_bytes();
    out.resize(116, b' ');
    out.extend([0u8; 8]); // no subsystem data
    out.extend(0x0100u16.to_le_bytes());
    out.extend(b"IM");
    let mut var = Vec::new();
    matrix(&mut var, variable_name(&model.id), &to_struct(model))?;
    if compress {
        let mut z = ZlibEncoder::new(Vec::new(), Compression::default());
        z.write_all(&var).map_err(mat_error)?;
        let data = z.finish().map_err(mat_error)?;
        out.extend(MI_COMPRESSED.to_le_bytes());
        out.extend(size(data.len())?.to_le_bytes());
        out.extend(data);
    } else {
        out.extend(var);
    }
    Ok(out)
}

/// The model as a compressed MAT-file (version 7), as MATLAB saves by
/// default; see the [module documentation](self) for the fields.
pub fn to_bytes(model: &Model) -> Result<Vec<u8>, Error> {
    write(model, true)
}

/// The model as an uncompressed MAT-file (version 6).
pub fn to_bytes_uncompressed(model: &Model) -> Result<Vec<u8>, Error> {
    write(model, false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_numbers_round_once_and_reject_overflow() {
        let sparse = |data: Vec<f64>| Value::Sparse { rows: 2, cols: 1, ir: vec![0, 1, 0, 0], jc: vec![0, 4], data };
        let values = sparse(vec![1e16, f64::INFINITY, 1., -1e16]).numbers().unwrap().unwrap();
        assert_eq!(values, [1., f64::INFINITY]);
        assert!(sparse(vec![f64::MAX, 1., f64::MAX, 1.]).numbers().is_err());
    }

    #[test]
    fn compressed_variables_share_the_expansion_limit() {
        let mut z = ZlibEncoder::new(Vec::new(), Compression::fast());
        z.write_all(&[0; 20000]).unwrap();
        let bytes = z.finish().unwrap();
        let mut remaining = 40000;
        for _ in 0..2 {
            assert_eq!(decompress(&bytes, &mut remaining).unwrap().len(), 20000);
        }
        assert_eq!(remaining, 0);
        assert!(decompress(&bytes, &mut remaining).is_err());
    }

    #[test]
    fn ids_and_rules() {
        assert_eq!(bracketed("atp[c]", false), Some(("atp", "c")));
        assert_eq!(bracketed("EX_glc(e)", false), None);
        assert_eq!(bracketed("[c]", false), None);
        assert_eq!(compartment_from_id("glc__D_e"), Some("e"));
        assert_eq!(compartment_from_id("glc(e)"), Some("e"));
        assert_eq!(compartment_from_id("h2o"), None);
        let genes = ["b1".to_string(), "b2".into(), "b3".into()];
        assert_eq!(rule_from_indices("x(1) | (x(2)&x(3))", &genes).unwrap(), "b1 or (b2 and b3)");
        assert!(rule_from_indices("x(4)", &genes).is_err());
    }

    #[test]
    fn invalid_charges_are_rejected_but_nan_means_missing() {
        let m = crate::io::json::parse(r#"{"metabolites":[{"id":"v"}],"reactions":[{"id":"x"}]}"#).unwrap();
        let mut vars = variables(&to_bytes(&m).unwrap()).unwrap();
        let Value::Struct { fields } = &mut vars[0].1 else { unreachable!() };
        for value in [0.5, 2147483648.0, f64::INFINITY, f64::NAN] {
            let (_, Value::Numeric { data, .. }) = fields.iter_mut().find(|(k, _)| k == "metCharges").unwrap() else {
                unreachable!()
            };
            data[0] = value;
            let mut input = Fields { fields, warnings: vec![] };
            let result = build(&mut input, None, &MatOptions::default());
            if value.is_nan() {
                assert_eq!(result.unwrap().metabolites[0].charge, None);
            } else {
                assert!(result.unwrap_err().to_string().contains("charge"));
            }
        }
    }

    #[test]
    fn errors_name_the_format() {
        let mut hdf5 = vec![0u8; 600];
        hdf5[..10].copy_from_slice(b"MATLAB 7.3");
        hdf5[512..520].copy_from_slice(HDF5_SIGNATURE);
        let e = parse(&hdf5).unwrap_err().to_string();
        assert!(e.contains("v7.3/HDF5 isn't supported; re-save with -v7"), "{e}");
        assert!(parse(b"hello").unwrap_err().to_string().contains("not a MAT-file"));
    }

    /// A big-endian file: the struct written by hand.
    #[test]
    fn big_endian() {
        fn el(out: &mut Vec<u8>, ty: u32, data: &[u8]) {
            out.extend(ty.to_be_bytes());
            out.extend((data.len() as u32).to_be_bytes());
            out.extend(data);
            out.resize(out.len().next_multiple_of(8), 0);
        }
        fn mat(out: &mut Vec<u8>, class: u32, dims: [i32; 2], name: &str, rest: &dyn Fn(&mut Vec<u8>)) {
            let mut b = Vec::new();
            el(&mut b, MI_UINT32, &[class.to_be_bytes(), 0u32.to_be_bytes()].concat());
            el(&mut b, MI_INT32, &[dims[0].to_be_bytes(), dims[1].to_be_bytes()].concat());
            el(&mut b, MI_INT8, name.as_bytes());
            rest(&mut b);
            el(out, MI_MATRIX, &b);
        }
        let text = |s: &'static str| {
            move |out: &mut Vec<u8>| {
                mat(out, CHAR as u32, [1, s.len() as i32], "", &|b| {
                    el(b, MI_UINT16, &s.encode_utf16().flat_map(u16::to_be_bytes).collect::<Vec<_>>())
                })
            }
        };
        let doubles = |x: &'static [f64]| {
            move |out: &mut Vec<u8>| {
                mat(out, DOUBLE as u32, [x.len() as i32, 1], "", &|b| {
                    el(b, MI_DOUBLE, &x.iter().flat_map(|v| v.to_be_bytes()).collect::<Vec<_>>())
                })
            }
        };
        type Field = (&'static str, Box<dyn Fn(&mut Vec<u8>)>);
        let fields: Vec<Field> = vec![
            ("rxns", Box::new(move |o: &mut Vec<u8>| mat(o, CELL as u32, [1, 1], "", &|b| text("EX_a")(b)))),
            ("mets", Box::new(move |o: &mut Vec<u8>| mat(o, CELL as u32, [1, 1], "", &|b| text("a[e]")(b)))),
            ("S", Box::new(doubles(&[-1.0]))),
            ("lb", Box::new(doubles(&[-10.0]))),
            ("ub", Box::new(doubles(&[1000.0]))),
            ("c", Box::new(doubles(&[1.0]))),
            ("osenseStr", Box::new(text("min"))),
        ];
        let mut file = b"MATLAB 5.0 MAT-file, big endian".to_vec();
        file.resize(124, b' ');
        file.extend(0x0100u16.to_be_bytes());
        file.extend(b"MI");
        mat(&mut file, STRUCT as u32, [1, 1], "toy", &|b| {
            b.extend(((4u32 << 16) | MI_INT32).to_be_bytes());
            b.extend(32u32.to_be_bytes());
            let mut names = vec![0u8; 32 * fields.len()];
            for (k, (n, _)) in fields.iter().enumerate() {
                names[k * 32..k * 32 + n.len()].copy_from_slice(n.as_bytes());
            }
            el(b, MI_INT8, &names);
            for (_, f) in &fields {
                f(b);
            }
        });
        let m = parse(&file).unwrap();
        assert_eq!(m.id, "toy");
        assert!(!m.maximize);
        assert_eq!(m.metabolites[0].id, "a_e");
        assert_eq!(m.metabolites[0].compartment, "e");
        assert_eq!(m.reactions[0].metabolites, vec![(0, -1.0)]);
        assert_eq!((m.reactions[0].lower_bound, m.reactions[0].objective_coefficient), (-10.0, 1.0));
    }
}
