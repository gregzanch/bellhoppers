//! GPU backend (see the `gpu` feature).

use crate::error::{BhError, Result};
use crate::math::C64;
use crate::ray::Model2D;
use crate::run2d::SourceCtx;
use crate::RunOptions;

/// `true` when the GPU backend can compute the field for this run.
pub(crate) fn supports(_m: &Model2D) -> bool {
    false
}

pub(crate) fn field_2d(_m: &Model2D, _src: &SourceCtx, _beams: &[usize], _opts: &RunOptions) -> Result<Vec<C64>> {
    Err(BhError::Gpu("bellhoppers was built without the `gpu` feature".into()))
}
