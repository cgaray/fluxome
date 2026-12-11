//! Tab completion: shells call `COMPLETE=<shell> fluxome ...`, and the ids
//! offered come from the model file already on the command line.

use std::ffi::OsStr;
use std::path::Path;

use clap_complete::engine::{ArgValueCompleter, CompletionCandidate, PathCompleter};
use fluxome::Model;

const EXTENSIONS: [&str; 7] = [".xml", ".sbml", ".json", ".mat", ".xml.gz", ".sbml.gz", ".json.gz"];

fn is_model(p: &Path) -> bool {
    let name = p.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    EXTENSIONS.iter().any(|e| name.ends_with(e))
}

/// Model files and folders.
pub fn model_file() -> ArgValueCompleter {
    ArgValueCompleter::new(PathCompleter::any().filter(|p| p.is_dir() || is_model(p)))
}

/// The first model file named on the command line being completed.
fn model_on_line() -> Option<Model> {
    let path = std::env::args_os().skip(1).map(std::path::PathBuf::from).find(|p| is_model(p) && p.is_file())?;
    fluxome::read(&path).ok()
}

/// Ids starting with `current` (ignoring case), with names as help.
fn ids<'a>(current: &OsStr, items: impl Iterator<Item = (&'a str, &'a str)>, suffix: &str) -> Vec<CompletionCandidate> {
    let current = current.to_string_lossy().to_ascii_lowercase();
    items
        .filter(|(id, _)| id.to_ascii_lowercase().starts_with(&current))
        .map(|(id, name)| {
            let c = CompletionCandidate::new(format!("{id}{suffix}"));
            if name.is_empty() { c } else { c.help(Some(name.to_string().into())) }
        })
        .collect()
}

fn reaction_ids(m: &Model) -> impl Iterator<Item = (&str, &str)> {
    m.reactions().iter().map(|r| (r.id.as_str(), r.name.as_str()))
}

/// Reaction ids.
pub fn reactions() -> ArgValueCompleter {
    ArgValueCompleter::new(|current: &OsStr| model_on_line().map_or_else(Vec::new, |m| ids(current, reaction_ids(&m), "")))
}

/// Gene ids, then reaction ids.
pub fn genes_or_reactions() -> ArgValueCompleter {
    ArgValueCompleter::new(|current: &OsStr| {
        model_on_line().map_or_else(Vec::new, |m| {
            let genes = m.genes().iter().map(|g| (g.id.as_str(), g.name.as_str()));
            ids(current, genes.chain(reaction_ids(&m)), "")
        })
    })
}

/// `REACTION=` for `--bounds`; nothing once the `=` is typed.
pub fn bounds() -> ArgValueCompleter {
    ArgValueCompleter::new(|current: &OsStr| {
        if current.to_string_lossy().contains('=') {
            return Vec::new();
        }
        model_on_line().map_or_else(Vec::new, |m| ids(current, reaction_ids(&m), "="))
    })
}

/// Reaction ids in `--objective`'s comma-separated list.
pub fn objective() -> ArgValueCompleter {
    ArgValueCompleter::new(|current: &OsStr| {
        let current = current.to_string_lossy();
        let (done, last) = current.rsplit_once(',').map_or(("", current.as_ref()), |(a, b)| (a, b));
        if last.contains('=') {
            return Vec::new();
        }
        let Some(m) = model_on_line() else { return Vec::new() };
        ids(OsStr::new(last), reaction_ids(&m), "")
            .into_iter()
            .map(|c| {
                let value = c.get_value().to_string_lossy();
                let full = if done.is_empty() { value.to_string() } else { format!("{done},{value}") };
                CompletionCandidate::new(full).help(c.get_help().cloned())
            })
            .collect()
    })
}

/// Reaction, metabolite and gene ids.
pub fn any_id() -> ArgValueCompleter {
    ArgValueCompleter::new(|current: &OsStr| {
        model_on_line().map_or_else(Vec::new, |m| {
            let mets = m.metabolites().iter().map(|x| (x.id.as_str(), x.name.as_str()));
            let genes = m.genes().iter().map(|g| (g.id.as_str(), g.name.as_str()));
            ids(current, reaction_ids(&m).chain(mets).chain(genes), "")
        })
    })
}
