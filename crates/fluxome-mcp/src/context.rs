//! Files: where tools may read and write, and models already read.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::SystemTime;

use fluxome::Model;

/// A model as read, with the problems found reading it.
pub struct Loaded {
    pub model: Model,
    pub warnings: Vec<String>,
}

type Stamp = (SystemTime, u64);

pub struct Context {
    /// Every path must be inside this directory, if set.
    root: Option<PathBuf>,
    cache: Mutex<HashMap<PathBuf, (Stamp, Arc<Loaded>)>>,
}

/// Models kept in memory; reading a genome-scale SBML file takes a while.
const CACHED: usize = 8;

impl Context {
    pub fn new(root: Option<PathBuf>) -> Result<Context, String> {
        let root = match root {
            Some(r) => Some(r.canonicalize().map_err(|e| format!("--root {}: {e}", r.display()))?),
            None => None,
        };
        Ok(Context { root, cache: Mutex::new(HashMap::new()) })
    }

    fn inside(&self, path: &Path, shown: &str) -> Result<(), String> {
        match &self.root {
            Some(root) if !path.starts_with(root) => Err(format!("{shown} is outside the directory this server may use")),
            _ => Ok(()),
        }
    }

    fn absolute(&self, p: &str) -> PathBuf {
        let p = Path::new(p);
        match &self.root {
            Some(root) if p.is_relative() => root.join(p),
            _ => p.to_path_buf(),
        }
    }

    /// An existing file, relative paths taken from the root (if set) or the
    /// working directory.
    pub fn resolve(&self, p: &str) -> Result<PathBuf, String> {
        let path = self.absolute(p).canonicalize().map_err(|e| format!("{p}: {e}"))?;
        self.inside(&path, p)?;
        Ok(path)
    }

    /// A file to create: its directory must exist and the file must not.
    pub fn resolve_new(&self, p: &str) -> Result<PathBuf, String> {
        let path = self.absolute(p);
        let name = path.file_name().ok_or_else(|| format!("{p}: not a file name"))?.to_owned();
        let dir = match path.parent() {
            Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
            _ => PathBuf::from("."),
        };
        let dir = dir.canonicalize().map_err(|e| format!("{p}: directory: {e}"))?;
        let path = dir.join(name);
        self.inside(&path, p)?;
        if path.symlink_metadata().is_ok() {
            return Err(format!("{p} exists; this server never overwrites files"));
        }
        Ok(path)
    }

    /// Writes `model` to `path` only if nothing is there by then: the model
    /// is written beside it, then hard-linked into place, which fails rather
    /// than replace a file.
    pub fn write_new(&self, model: &Model, path: &Path) -> Result<(), String> {
        static N: AtomicU64 = AtomicU64::new(0);
        let name = path.file_name().expect("a file name").to_string_lossy();
        let tmp =
            path.with_file_name(format!(".fluxome-mcp-{}-{}-{name}", std::process::id(), N.fetch_add(1, Ordering::Relaxed)));
        fluxome::io::write(model, &tmp).map_err(|e| e.to_string())?;
        let linked = std::fs::hard_link(&tmp, path);
        let _ = std::fs::remove_file(&tmp);
        linked.map_err(|e| match e.kind() {
            std::io::ErrorKind::AlreadyExists => format!("{} exists; this server never overwrites files", path.display()),
            _ => format!("{}: {e}", path.display()),
        })
    }

    /// The model in `p`, read once and kept while the file is unchanged.
    pub fn load(&self, p: &str) -> Result<Arc<Loaded>, String> {
        let path = self.resolve(p)?;
        let meta = path.metadata().map_err(|e| format!("{p}: {e}"))?;
        let stamp = (meta.modified().unwrap_or(SystemTime::UNIX_EPOCH), meta.len());
        if let Some((s, m)) = self.cache.lock().expect("cache lock").get(&path)
            && *s == stamp
        {
            return Ok(m.clone());
        }
        let (model, warnings) = fluxome::io::read_with_warnings(&path).map_err(|e| e.to_string())?;
        let loaded = Arc::new(Loaded { model, warnings });
        let mut cache = self.cache.lock().expect("cache lock");
        if cache.len() >= CACHED {
            cache.clear();
        }
        cache.insert(path, (stamp, loaded.clone()));
        Ok(loaded)
    }
}
