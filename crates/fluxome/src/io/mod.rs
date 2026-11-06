//! Model files: COBRA JSON ([`json`]), SBML ([`sbml`]) and COBRA Toolbox
//! MATLAB files ([`mat`]).

pub mod json;
pub mod mat;
pub mod sbml;

use std::path::Path;

use crate::{Error, Model};

/// Reads a model by file extension: `.json`, `.xml`/`.sbml` (SBML, with the
/// default [`sbml::SbmlOptions`]) or `.mat` (COBRA Toolbox, with the default
/// [`mat::MatOptions`]).
pub fn read(path: impl AsRef<Path>) -> Result<Model, Error> {
    read_with_warnings(path).map(|(model, _)| model)
}

/// Like [`read`], also returning the problems found reading the file.
pub fn read_with_warnings(path: impl AsRef<Path>) -> Result<(Model, Vec<String>), Error> {
    let path = path.as_ref();
    let text = || std::fs::read_to_string(path).map_err(|e| Error::io(path, e));
    match extension(path).as_str() {
        "json" => Ok((json::parse(&text()?)?, Vec::new())),
        "xml" | "sbml" => sbml::parse_with(&text()?, &sbml::SbmlOptions::default()).map(|r| (r.model, r.warnings)),
        "mat" => {
            let bytes = std::fs::read(path).map_err(|e| Error::io(path, e))?;
            mat::parse_with(&bytes, &mat::MatOptions::default()).map(|r| (r.model, r.warnings))
        }
        ext => Err(Error::Model(format!("unknown model file type {ext:?}"))),
    }
}

/// Writes a model by file extension: `.json` (COBRA JSON), `.xml`/`.sbml`
/// (SBML Level 3 with fbc, see [`sbml::to_string`]) or `.mat` (a compressed
/// COBRA Toolbox MAT-file, see [`mat::to_bytes`]).
pub fn write(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    match extension(path).as_str() {
        "json" => write_json(model, path),
        "xml" | "sbml" => write_sbml(model, path),
        "mat" => write_mat(model, path),
        ext => Err(Error::Model(format!("unknown model file type {ext:?}"))),
    }
}

/// Writes a model as COBRA JSON.
pub fn write_json(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    std::fs::write(path, json::to_string(model)?).map_err(|e| Error::io(path, e))
}

/// Writes a model as SBML (see [`sbml::to_string`]).
pub fn write_sbml(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    std::fs::write(path, sbml::to_string(model)?).map_err(|e| Error::io(path, e))
}

/// Writes a model as a compressed COBRA Toolbox MAT-file (see [`mat::to_bytes`]).
pub fn write_mat(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    std::fs::write(path, mat::to_bytes(model)?).map_err(|e| Error::io(path, e))
}

fn extension(path: &Path) -> String {
    path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase()
}
