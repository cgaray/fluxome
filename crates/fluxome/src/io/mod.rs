//! Model files: COBRA JSON ([`json`]), SBML ([`sbml`]) and COBRA Toolbox
//! MATLAB files ([`mat`]). [`read()`] and [`write()`] also take gzipped files,
//! such as BiGG's `.xml.gz`, by a trailing `.gz`.

pub mod json;
pub mod mat;
pub mod sbml;

use std::io::{Read, Write};
use std::path::Path;

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;

use crate::{Error, Model};

/// Resolve ID rewrites as a set. Keeping an original ID after a collision
/// can block another rewrite, e.g. x, R_x, R_R_x. Follow that chain once.
fn clean_ids<'a>(
    ids: impl Iterator<Item = &'a str>,
    clean: impl Fn(&str) -> String,
    warnings: &mut Vec<String>,
) -> indexmap::IndexMap<&'a str, String> {
    let mut names = indexmap::IndexMap::new();
    for id in ids {
        names.entry(id).or_insert_with(|| clean(id));
    }
    let mut claims = std::collections::HashMap::new();
    let mut keep = indexmap::IndexSet::new();
    for (&id, target) in &names {
        if let Some(other) = claims.insert(target.as_str(), id) {
            keep.extend([other, id]);
        }
    }
    let mut i = 0;
    while let Some(id) = keep.get_index(i) {
        if let Some(&other) = claims.get(id) {
            keep.insert(other);
        }
        i += 1;
    }
    for id in keep {
        let target = &mut names[id];
        if target != id {
            warnings.push(format!("id {id} kept as is: cleaning it gives {target}, which is taken"));
            id.clone_into(target);
        }
    }
    names
}

/// Accept integer-valued floats, but never round or saturate a charge.
fn charge(id: &str, value: f64) -> Result<i32, Error> {
    let integer = value as i32;
    if f64::from(integer) != value {
        return Err(Error::Model(format!("metabolite {id:?}: charge {value} must be a 32-bit integer")));
    }
    Ok(integer)
}

/// Reads a model by file extension: `.json`, `.xml`/`.sbml` (SBML, with the
/// default [`sbml::SbmlOptions`]) or `.mat` (COBRA Toolbox, with the default
/// [`mat::MatOptions`]), each optionally gzipped (`.xml.gz`).
pub fn read(path: impl AsRef<Path>) -> Result<Model, Error> {
    read_with_warnings(path).map(|(model, _)| model)
}

/// Like [`read`], also returning the problems found reading the file.
pub fn read_with_warnings(path: impl AsRef<Path>) -> Result<(Model, Vec<String>), Error> {
    let path = path.as_ref();
    if path.is_dir() {
        return Err(Error::Model(format!("{} is a directory, not a model file", path.display())));
    }
    let (format, gzipped) = format(path)?;
    let bytes = std::fs::read(path).map_err(|e| Error::io(path, e))?;
    decode(path, &bytes, gzipped, |_| format)
}

/// Reads an uploaded file and returns its warnings. Unlike [`read_with_warnings`],
/// this accepts unknown extensions. A MATLAB header or a leading JSON object
/// can identify the format after decompression. Otherwise assume SBML.
pub fn read_bytes(name: &str, bytes: &[u8]) -> Result<(Model, Vec<String>), Error> {
    // Upload names are labels, so even ".gz" by itself denotes gzip.
    let lower = name.to_ascii_lowercase();
    let stem = lower.strip_suffix(".gz");
    let label = stem.unwrap_or(&lower);
    decode(Path::new(name), bytes, stem.is_some(), |data| {
        if label.ends_with(".mat") || data.starts_with(b"MATLAB") {
            Format::Mat
        } else if label.ends_with(".json") || data.trim_ascii_start().starts_with(b"{") {
            Format::Json
        } else {
            Format::Sbml
        }
    })
}

// Limit expanded bytes, including concatenated gzip members.
const MAX_EXPANDED: usize = 512 * 1024 * 1024;

fn gunzip(bytes: &[u8], limit: usize) -> std::io::Result<Vec<u8>> {
    let mut data = Vec::new();
    MultiGzDecoder::new(bytes).take(limit as u64 + 1).read_to_end(&mut data)?;
    if data.len() > limit {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, format!("gzip expands beyond {limit} bytes")));
    }
    Ok(data)
}

fn decode(path: &Path, bytes: &[u8], gzipped: bool, select: impl FnOnce(&[u8]) -> Format) -> Result<(Model, Vec<String>), Error> {
    let unpacked;
    let data = if gzipped {
        unpacked = gunzip(bytes, MAX_EXPANDED).map_err(|e| Error::io(path, e))?;
        unpacked.as_slice()
    } else {
        bytes
    };
    let text = || std::str::from_utf8(data).map_err(|_| Error::Model(format!("{} is not UTF-8 text", path.display())));
    match select(data) {
        Format::Json => Ok((json::parse(text()?)?, Vec::new())),
        Format::Sbml => sbml::parse_with(text()?, &sbml::SbmlOptions::default()).map(|r| (r.model, r.warnings)),
        Format::Mat => mat::parse_with(data, &mat::MatOptions::default()).map(|r| (r.model, r.warnings)),
    }
}

// Keep the old file intact until the entire replacement has been written.
fn replace_file(path: &Path, bytes: impl AsRef<[u8]>) -> std::io::Result<()> {
    use std::io::{Error, ErrorKind};

    let target = if path.is_symlink() { path.canonicalize()? } else { path.to_owned() };
    let builder = &mut tempfile::Builder::new();
    let previous = match target.metadata() {
        Ok(meta) => {
            if !meta.is_file() || meta.permissions().readonly() {
                return Err(Error::new(ErrorKind::PermissionDenied, "expected a writable regular file"));
            }
            // Check actual write access without truncating the destination.
            std::fs::OpenOptions::new().write(true).open(&target)?;
            Some(meta.permissions())
        }
        Err(e) if e.kind() == ErrorKind::NotFound => {
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                builder.permissions(std::fs::Permissions::from_mode(0o666));
            }
            None
        }
        Err(e) => return Err(e),
    };
    let mut tmp = builder.tempfile_in(target.parent().unwrap_or(Path::new(".")))?;
    tmp.write_all(bytes.as_ref())?;
    // Creation applies the process umask. Restore ordinary access bits only
    // after writing, without copying setuid or setgid to a new file.
    if let Some(permissions) = previous {
        #[cfg(unix)]
        let permissions = {
            use std::os::unix::fs::PermissionsExt;
            std::fs::Permissions::from_mode(permissions.mode() & 0o777)
        };
        tmp.as_file().set_permissions(permissions)?;
    }
    tmp.as_file().sync_all()?;
    tmp.persist(target).map_err(|e| e.error)?;
    Ok(())
}

/// Known export losses and interoperability risks for this destination.
/// Does not touch the file. An empty list does not certify a lossless conversion.
pub fn write_warnings(model: &Model, path: impl AsRef<Path>) -> Result<Vec<String>, Error> {
    let mut warnings = Vec::new();
    match format(path.as_ref())?.0 {
        Format::Json => {
            if !model.maximize {
                warnings.push("JSON objective_direction is a Fluxome extension. Other readers may maximize instead.".into());
            }
            if !model.constraints().is_empty() {
                warnings.push("JSON constraints are a Fluxome extension. Other readers may ignore them.".into());
            }
        }
        Format::Sbml => {
            if !model.maximize && model.reactions.iter().all(|r| r.objective_coefficient == 0.0) {
                warnings.push("SBML omits an empty objective, so its minimization direction will be lost.".into());
            }
        }
        Format::Mat => mat::write_warnings(model, &mut warnings),
    }
    Ok(warnings)
}

/// Writes a model by file extension: `.json` (COBRA JSON), `.xml`/`.sbml`
/// (SBML Level 3 with fbc, see [`sbml::to_string`]) or `.mat` (a compressed
/// COBRA Toolbox MAT-file, see [`mat::to_bytes`]); a trailing `.gz` gzips it.
pub fn write(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    if path.is_dir() {
        return Err(Error::Model(format!("{} is a directory; give a file name", path.display())));
    }
    let (format, gzipped) = format(path)?;
    let bytes = match format {
        Format::Json => json::to_string(model)?.into_bytes(),
        Format::Sbml => sbml::to_string(model)?.into_bytes(),
        Format::Mat => mat::to_bytes(model)?,
    };
    let bytes = if gzipped {
        let mut gz = GzEncoder::new(Vec::new(), Compression::default());
        gz.write_all(&bytes).and_then(|()| gz.finish()).map_err(|e| Error::io(path, e))?
    } else {
        bytes
    };
    replace_file(path, bytes).map_err(|e| Error::io(path, e))
}

/// Writes a model as COBRA JSON.
pub fn write_json(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    replace_file(path, json::to_string(model)?).map_err(|e| Error::io(path, e))
}

/// Writes a model as SBML (see [`sbml::to_string`]).
pub fn write_sbml(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    replace_file(path, sbml::to_string(model)?).map_err(|e| Error::io(path, e))
}

/// Writes a model as a compressed COBRA Toolbox MAT-file (see [`mat::to_bytes`]).
pub fn write_mat(model: &Model, path: impl AsRef<Path>) -> Result<(), Error> {
    let path = path.as_ref();
    replace_file(path, mat::to_bytes(model)?).map_err(|e| Error::io(path, e))
}

enum Format {
    Json,
    Sbml,
    Mat,
}

/// The format by extension, and whether the file is gzipped (`.json.gz`).
fn format(path: &Path) -> Result<(Format, bool), Error> {
    let extension = |p: &Path| p.extension().and_then(|e| e.to_str()).unwrap_or_default().to_ascii_lowercase();
    let mut ext = extension(path);
    let gzipped = ext == "gz";
    if gzipped {
        ext = extension(Path::new(path.file_stem().unwrap_or_default()));
    }
    let format = match ext.as_str() {
        "json" => Format::Json,
        "xml" | "sbml" => Format::Sbml,
        "mat" => Format::Mat,
        ext => return Err(Error::Model(format!("unknown model file type {ext:?}"))),
    };
    Ok((format, gzipped))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replacement_preserves_readonly_file_and_cleans_up() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("shared file.json");
        replace_file(&path, b"original").unwrap();
        let writable = path.metadata().unwrap().permissions();
        let mut readonly = writable.clone();
        readonly.set_readonly(true);
        std::fs::set_permissions(&path, readonly).unwrap();
        let failure = replace_file(&path, b"partial").unwrap_err();
        assert_eq!(failure.kind(), std::io::ErrorKind::PermissionDenied);
        assert_eq!(std::fs::read(&path).unwrap(), b"original");
        assert_eq!(dir.path().read_dir().unwrap().count(), 1);

        std::fs::set_permissions(&path, writable).unwrap();
        replace_file(&path, b"new").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"new");
        assert_eq!(dir.path().read_dir().unwrap().count(), 1);
    }

    #[cfg(windows)]
    #[test]
    fn replacement_fails_cleanly_when_windows_denies_rename() {
        use std::os::windows::fs::OpenOptionsExt;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("locked.json");
        std::fs::write(&path, b"original").unwrap();
        // Allow reads and writes but deny delete sharing. This forces the
        // final rename to fail after the temporary file has been written.
        let held = std::fs::OpenOptions::new().read(true).share_mode(0x1 | 0x2).open(&path).unwrap();
        assert!(replace_file(&path, b"replacement").is_err());
        assert_eq!(std::fs::read(&path).unwrap(), b"original");
        assert_eq!(dir.path().read_dir().unwrap().count(), 1);

        drop(held);
        replace_file(&path, b"replacement").unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), b"replacement");
    }

    #[test]
    fn uploads_detect_content_after_decompression_but_paths_require_an_extension() {
        let json = br#" {"id":"test","metabolites":[],"reactions":[],"genes":[]}"#;
        let mut gz = GzEncoder::new(Vec::new(), Compression::fast());
        gz.write_all(json).unwrap();
        let compressed = gz.finish().unwrap();
        let pair = compressed.repeat(2);
        assert_eq!(gunzip(&pair, json.len() * 2).unwrap(), json.repeat(2));
        assert!(gunzip(&pair, json.len() * 2 - 1).is_err());

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sample.JSON.GZ");
        std::fs::write(&path, &compressed).unwrap();
        let (model, warnings) = read_with_warnings(&path).unwrap();
        assert_eq!(model.id, "test");
        for (name, bytes) in
            [("upload", json.as_slice()), ("upload.dat.GZ", compressed.as_slice()), (".gz", compressed.as_slice())]
        {
            let (uploaded, notes) = read_bytes(name, bytes).unwrap();
            assert_eq!(uploaded.id, model.id);
            assert_eq!(notes, warnings);
        }
        let unknown = dir.path().join("upload");
        std::fs::write(&unknown, json).unwrap();
        assert!(read(unknown).unwrap_err().to_string().contains("unknown model file type"));
        assert!(matches!(read_bytes("broken.json.gz", json), Err(Error::Io { .. })));
        assert!(read_bytes("bad.json", &[0xff]).unwrap_err().to_string().contains("UTF-8"));
    }
}
