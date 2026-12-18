//! GPU backend.
//!
//! With the `gpu` feature, the field (TL) calculation of the 2D model can run its beam
//! influence on a GPU through [wgpu](https://wgpu.rs) (Vulkan, Metal, DX12 or WebGPU; any
//! vendor, including NVIDIA cards, without CUDA).
//!
//! The rays are still traced on the CPU, in double precision and in parallel: WGSL has no
//! double precision, and single precision is not enough to trace a ray for hundreds of
//! wavelengths. What moves to the GPU is the part that grows with the size of the receiver
//! grid: adding each beam to every receiver it reaches.

use crate::error::Result;
use crate::math::C64;
use crate::ray::Model2D;
use crate::run2d::SourceCtx;
use crate::RunOptions;

#[cfg(feature = "gpu")]
mod wgpu_impl;
#[cfg(feature = "gpu")]
pub use wgpu_impl::GpuContext;

/// `true` when this build includes the GPU backend.
pub const fn available() -> bool {
    cfg!(feature = "gpu")
}

/// `true` when the GPU backend can compute the field for this run: geometric hat or
/// Gaussian beams in Cartesian coordinates on a rectilinear receiver grid.
pub(crate) fn supports(m: &Model2D) -> bool {
    cfg!(feature = "gpu")
        && matches!(m.run_type[0], b'C' | b'S' | b'I')
        && matches!(m.beam_kind[0], b'G' | b'^' | b'B')
        && m.run_type[4] != b'I'
}

#[cfg(feature = "gpu")]
pub(crate) fn field_2d(m: &Model2D, src: &SourceCtx, beams: &[usize], opts: &RunOptions) -> Result<Vec<C64>> {
    let ctx = match &opts.gpu {
        Some(c) => c.clone(),
        None => GpuContext::global()?,
    };
    wgpu_impl::field_2d(&ctx, m, src, beams)
}

#[cfg(not(feature = "gpu"))]
pub(crate) fn field_2d(_m: &Model2D, _src: &SourceCtx, _beams: &[usize], _opts: &RunOptions) -> Result<Vec<C64>> {
    Err(crate::error::BhError::Gpu("bellhoppers was built without the `gpu` feature".into()))
}
