//! # bellhoppers
//!
//! A pure-Rust rewrite of the BELLHOP / BELLHOP3D Gaussian beam tracing models for
//! underwater acoustics (Michael B. Porter's Acoustics Toolbox), multithreaded and with an
//! optional GPU backend.
//!
//! ```no_run
//! use bellhoppers::{Environment, RunOptions, Output};
//!
//! // read MunkB_Coh.env (plus any .bty / .ati / .ssp / .brc / .trc / .sbp files it uses)
//! let env = Environment::from_files("at/tests/Munk/MunkB_Coh")?;
//! let out = bellhoppers::run(&env, &RunOptions::default())?;
//! if let Output::Field(field) = &out {
//!     println!("TL at the first receiver: {:.1} dB", field.tl(0, 0, 0));
//! }
//! // optionally write the same files BELLHOP would
//! bellhoppers::write_output("MunkB_Coh", &env, &out)?;
//! # Ok::<(), bellhoppers::BhError>(())
//! ```

pub mod arrivals;
pub mod atten;
pub mod boundary;
pub mod builder;
pub mod env;
pub mod error;
pub mod gpu;
pub mod influence;
pub mod ldio;
pub mod math;
pub mod output;
mod par;
pub mod ray;
pub mod refcoef;
pub mod results;
pub mod run2d;
pub mod spline;
pub mod ssp;
pub mod three_d;

pub use arrivals::Arrival;
pub use builder::{linspace, Bc, BeamKind, EnvBuilder, RunKind, SspKind};
pub use env::{Angles, Beam, BeamBox, Environment, HalfSpace, Positions};
pub use error::{BhError, Result};
pub use output::write_output;
pub use results::{Arrivals, Field, Output, RayPath};

/// Where the heavy lifting of a field calculation is done.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Backend {
    /// Multithreaded CPU (always available).
    #[default]
    Cpu,
    /// GPU through wgpu; an error is returned if no adapter is available or the run type
    /// is not supported on the GPU.
    Gpu,
    /// Use the GPU when it is available and supports the run, otherwise the CPU.
    Auto,
}

/// Options for [`run`].
#[derive(Clone, Default)]
pub struct RunOptions {
    /// Number of worker threads (`None`: all cores).
    pub threads: Option<usize>,
    pub backend: Backend,
    /// GPU context to use (`None`: a process-wide context created on first use).
    #[cfg(feature = "gpu")]
    pub gpu: Option<std::sync::Arc<gpu::GpuContext>>,
}

/// Runs the model described by `env`: BELLHOP for a 2D environment, BELLHOP3D for a 3D one.
pub fn run(env: &Environment, opts: &RunOptions) -> Result<Output> {
    if env.three_d {
        three_d::run3d(env, opts)
    } else {
        run2d::run2d(env, opts)
    }
}
