//! BELLHOP3D: the 3D and Nx2D models.

use crate::env::{Environment, HalfSpace};
use crate::error::{BhError, Result};
use crate::results::Output;
use crate::RunOptions;
use std::path::Path;

/// Data that only the 3D model needs.
#[derive(Debug, Clone, Default)]
pub struct Env3D {}

impl Env3D {
    pub(crate) fn read(_root: &Path, _top: &HalfSpace, _bot: &HalfSpace) -> Result<Env3D> {
        Ok(Env3D {})
    }
}

/// Runs the 3D model.
pub fn run3d(_env: &Environment, _opts: &RunOptions) -> Result<Output> {
    Err(BhError::fatal("BELLHOP3D", "the 3D model is not available in this build"))
}
