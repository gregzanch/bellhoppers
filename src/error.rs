//! Error type shared by the whole crate.

use std::fmt;

/// Errors produced while reading an environment or running a model.
///
/// The original Fortran program stops with `ERROUT( routine, message )`; the same
/// routine / message pairs are carried here so that diagnostics stay familiar.
#[derive(Debug, Clone)]
pub enum BhError {
    /// A fatal condition in the model (mirrors Fortran `ERROUT`).
    Fatal { routine: String, message: String },
    /// A problem reading or parsing an input file.
    Input { file: String, line: usize, message: String },
    /// An I/O failure.
    Io(String),
    /// A problem with the GPU backend.
    Gpu(String),
}

impl BhError {
    pub fn fatal(routine: &str, message: impl Into<String>) -> Self {
        BhError::Fatal { routine: routine.to_string(), message: message.into() }
    }
}

impl fmt::Display for BhError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BhError::Fatal { routine, message } => write!(f, "{routine}: {message}"),
            BhError::Input { file, line, message } => {
                write!(f, "{file}:{line}: {message}")
            }
            BhError::Io(m) => write!(f, "I/O error: {m}"),
            BhError::Gpu(m) => write!(f, "GPU error: {m}"),
        }
    }
}

impl std::error::Error for BhError {}

impl From<std::io::Error> for BhError {
    fn from(e: std::io::Error) -> Self {
        BhError::Io(e.to_string())
    }
}

pub type Result<T> = std::result::Result<T, BhError>;
