use std::path::PathBuf;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{path}: {source}")]
    Io { path: PathBuf, source: std::io::Error },
    #[error("JSON: {0}")]
    Json(#[from] serde_json::Error),
    #[error("SBML: {0}")]
    Sbml(String),
    #[error("MAT-file: {0}")]
    Mat(String),
    /// An id or index that the model doesn't have, with the closest id.
    #[error("no {kind} {id:?}{}", suggestion.as_ref().map(|s| format!(" (did you mean {s:?}?)")).unwrap_or_default())]
    NotFound { kind: &'static str, id: String, suggestion: Option<String> },
    #[error("gene rule {rule:?}: {message}")]
    Gpr { rule: String, message: String },
    #[error("reaction equation {equation:?}: {message}")]
    Equation { equation: String, message: String },
    #[error("model: {0}")]
    Model(String),
    #[error("solver: {0}")]
    Solver(String),
    /// The LP has no optimum: see [`Error::is_infeasible`].
    #[error("the problem is {0}")]
    NotOptimal(crate::Status),
}

impl Error {
    pub(crate) fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Error {
        Error::Io { path: path.into(), source }
    }

    /// No flux distribution satisfies the bounds and constraints, e.g. after
    /// a lethal deletion.
    pub fn is_infeasible(&self) -> bool {
        matches!(self, Error::NotOptimal(crate::Status::Infeasible))
    }

    /// The objective can grow without limit.
    pub fn is_unbounded(&self) -> bool {
        matches!(self, Error::NotOptimal(crate::Status::Unbounded))
    }
}
