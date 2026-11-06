//! Model files: COBRA JSON ([`json`]) and SBML ([`sbml`]).

pub mod json;
pub mod sbml;

use std::path::Path;

use crate::{Error, Model};

/// Reads a model by file extension: `.json`, or `.xml`/`.sbml` (SBML, with
/// the default [`sbml::SbmlOptions`]).
pub fn read(path: impl AsRef<Path>) -> Result<Model, Error> {
    read_with_warnings(path).map(|(model, _)| model)
}

/// Like [`read`], also returning the problems found reading the file.
pub fn read_with_warnings(path: impl AsRef<Path>) -> Result<(Model, Vec<String>), Error> {
    let path = path.as_ref();
    let text = std::fs::read_to_string(path).map_err(|e| Error::io(path, e))?;
    match extension(path).as_str() {
        "json" => Ok((json::parse(&text)?, Vec::new())),
        "xml" | "sbml" => sbml::parse_with(&text, &sbml::SbmlOptions::default()).map(|r| (r.model, r.warnings)),
        ext => Err(Error::Model(format!("unknown model file type {ext:?}"))),
    }
}

/// Writes a model by file extension: `.json` (COBRA JSON), or `.xml`/`.sbml`
/// (SBML Level 3 with fbc, see [`sbml::to_string`]).
pub fn write(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    match extension(path).as_str() {
        "json" => write_json(model, path),
        "xml" | "sbml" => write_sbml(model, path),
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

fn extension(path: &Path) -> String {
    path.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase()
}
