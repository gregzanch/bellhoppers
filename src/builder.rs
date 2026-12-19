//! Building an [`Environment`] from code, without input files.
//!
//! [`EnvBuilder`] writes the same environment description BELLHOP reads from a `.env` file
//! and hands it to the same parser, so a set-up built here behaves exactly like the
//! equivalent file.

use crate::boundary::Boundary;
use crate::env::Environment;
use crate::error::{BhError, Result};
use crate::three_d::bdry3d::Bdry3D;
use std::fmt::Write;

/// Boundary condition at the top or the bottom of the water column.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Bc {
    /// Pressure release (the sea surface).
    Vacuum,
    /// Perfectly rigid.
    Rigid,
    /// Acousto-elastic half-space: compressional and shear speeds (m/s), density (g/cm³)
    /// and attenuations (dB per wavelength).
    HalfSpace { cp: f64, cs: f64, rho: f64, atten_p: f64, atten_s: f64 },
    /// Sediment described by its mean grain size (phi units, -1 to 9).
    GrainSize(f64),
}

/// What a run computes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunKind {
    Rays,
    Eigenrays,
    Arrivals,
    CoherentTl,
    SemiCoherentTl,
    IncoherentTl,
}

/// The kind of beam used to turn rays into a field.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BeamKind {
    /// Geometric hat-shaped beams in Cartesian coordinates (BELLHOP's default, `G`).
    Hat,
    /// Geometric hat-shaped beams in ray-centered coordinates (`g`).
    HatRayCentered,
    /// Geometric Gaussian beams in Cartesian coordinates (`B`).
    Gaussian,
    /// Geometric Gaussian beams in ray-centered coordinates (`b`, 3D only).
    GaussianRayCentered,
    /// Simple Gaussian beams (`S`, 2D and Nx2D).
    SimpleGaussian,
}

/// Interpolation of the sound speed between profile points.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SspKind {
    /// Linear in the sound speed (`C`).
    CLinear,
    /// Linear in the index of refraction squared (`N`).
    N2Linear,
    /// Cubic spline (`S`).
    Spline,
    /// Monotone piecewise cubic (`P`).
    Pchip,
}

/// `n` equally spaced values from `a` to `b` inclusive.
pub fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    match n {
        0 => Vec::new(),
        1 => vec![a],
        _ => (0..n).map(|i| a + (b - a) * i as f64 / (n as f64 - 1.0)).collect(),
    }
}

/// Builder for an [`Environment`]. Depths and ranges are in metres, angles in degrees,
/// the frequency in Hz.
///
/// ```
/// use bellhoppers::{Bc, BeamKind, EnvBuilder, Output, RunKind, RunOptions};
///
/// let env = EnvBuilder::new(100.0)
///     .title("isovelocity waveguide")
///     .ssp(&[(0.0, 1500.0), (100.0, 1500.0)])
///     .bottom(Bc::HalfSpace { cp: 1600.0, cs: 0.0, rho: 1.8, atten_p: 0.5, atten_s: 0.0 })
///     .source_depths(&[25.0])
///     .receiver_depths(&bellhoppers::linspace(0.0, 100.0, 51))
///     .receiver_ranges(&bellhoppers::linspace(100.0, 5000.0, 50))
///     .beam_fan(201, -45.0, 45.0)
///     .run(RunKind::CoherentTl, BeamKind::Gaussian)
///     .build()?;
/// let out = bellhoppers::run(&env, &RunOptions::default())?;
/// let field = out.field().unwrap();
/// assert!(field.tl(0, 12, 10).is_finite());
/// # Ok::<(), bellhoppers::BhError>(())
/// ```
#[derive(Debug, Clone)]
pub struct EnvBuilder {
    title: String,
    freq: f64,
    /// `None`: 2D (BELLHOP); `Some( full_3d )`: BELLHOP3D, Nx2D or full 3D.
    three_d: Option<bool>,
    ssp_kind: SspKind,
    ssp: Vec<(f64, f64)>,
    munk_depth: Option<f64>,
    top: Bc,
    bottom: Bc,
    sx: Vec<f64>,
    sy: Vec<f64>,
    sz: Vec<f64>,
    rz: Vec<f64>,
    rr: Vec<f64>,
    theta: Vec<f64>,
    run: RunKind,
    beam: BeamKind,
    line_source: bool,
    alpha: Option<(usize, Vec<f64>)>,
    beta: Option<(usize, Vec<f64>)>,
    step: f64,
    box_z: Option<f64>,
    box_r: Option<f64>,
    box_xy: Option<(f64, f64)>,
    bty: Option<(Vec<[f64; 2]>, bool)>,
    ati: Option<(Vec<[f64; 2]>, bool)>,
    bty3: Option<(Vec<f64>, Vec<f64>, Vec<f64>, bool)>,
    ati3: Option<(Vec<f64>, Vec<f64>, Vec<f64>, bool)>,
}

impl EnvBuilder {
    /// A 2D set-up at `freq` Hz with a vacuum above and a rigid bottom until told otherwise.
    pub fn new(freq: f64) -> EnvBuilder {
        EnvBuilder {
            title: String::new(),
            freq,
            three_d: None,
            ssp_kind: SspKind::CLinear,
            ssp: Vec::new(),
            munk_depth: None,
            top: Bc::Vacuum,
            bottom: Bc::Rigid,
            sx: vec![0.0],
            sy: vec![0.0],
            sz: Vec::new(),
            rz: Vec::new(),
            rr: Vec::new(),
            theta: vec![0.0],
            run: RunKind::CoherentTl,
            beam: BeamKind::Hat,
            line_source: false,
            alpha: None,
            beta: None,
            step: 0.0,
            box_z: None,
            box_r: None,
            box_xy: None,
            bty: None,
            ati: None,
            bty3: None,
            ati3: None,
        }
    }

    pub fn title(mut self, title: &str) -> Self {
        self.title = title.replace('\'', " ");
        self
    }

    /// Sound speed profile as ( depth m, sound speed m/s ) pairs from the surface to the
    /// bottom; the first and last depths are the top and bottom of the water column.
    pub fn ssp(mut self, profile: &[(f64, f64)]) -> Self {
        self.ssp = profile.to_vec();
        self.munk_depth = None;
        self
    }

    /// How the sound speed is interpolated between the profile points (default: c-linear).
    pub fn ssp_kind(mut self, kind: SspKind) -> Self {
        self.ssp_kind = kind;
        self
    }

    /// The analytic Munk profile over a water column of the given depth.
    pub fn munk_profile(mut self, depth: f64) -> Self {
        self.munk_depth = Some(depth);
        self
    }

    pub fn top(mut self, bc: Bc) -> Self {
        self.top = bc;
        self
    }

    pub fn bottom(mut self, bc: Bc) -> Self {
        self.bottom = bc;
        self
    }

    pub fn source_depths(mut self, z: &[f64]) -> Self {
        self.sz = z.to_vec();
        self
    }

    pub fn receiver_depths(mut self, z: &[f64]) -> Self {
        self.rz = z.to_vec();
        self
    }

    /// Receiver ranges in metres.
    pub fn receiver_ranges(mut self, r: &[f64]) -> Self {
        self.rr = r.to_vec();
        self
    }

    /// The source emits as a line source (Cartesian geometry) instead of a point source.
    pub fn line_source(mut self, yes: bool) -> Self {
        self.line_source = yes;
        self
    }

    /// `n` beams with declination angles equally spaced from `min` to `max` degrees
    /// (positive angles point down). `n = 0` lets the model choose the number.
    pub fn beam_fan(mut self, n: usize, min: f64, max: f64) -> Self {
        self.alpha = Some((n, if n == 1 { vec![min] } else { vec![min, max] }));
        self
    }

    /// Explicit declination angles in degrees (equally spaced for field calculations).
    pub fn beam_angles(mut self, alpha: &[f64]) -> Self {
        self.alpha = Some((alpha.len(), alpha.to_vec()));
        self
    }

    pub fn run(mut self, run: RunKind, beam: BeamKind) -> Self {
        self.run = run;
        self.beam = beam;
        self
    }

    /// Step along the rays in metres (0, the default, picks a tenth of the water depth).
    pub fn step(mut self, deltas: f64) -> Self {
        self.step = deltas;
        self
    }

    /// Rays are stopped beyond this depth and range (m). Defaults to just outside the
    /// water column and the last receiver.
    pub fn ray_box(mut self, z: f64, r: f64) -> Self {
        self.box_z = Some(z);
        self.box_r = Some(r);
        self
    }

    /// Bathymetry of a 2D run as ( range m, depth m ) points; `curvilinear` smooths the
    /// bottom between the points instead of using straight segments.
    pub fn bathymetry(mut self, points: &[[f64; 2]], curvilinear: bool) -> Self {
        self.bty = Some((points.to_vec(), curvilinear));
        self
    }

    /// Altimetry (the shape of the surface) of a 2D run, as for [`EnvBuilder::bathymetry`].
    pub fn altimetry(mut self, points: &[[f64; 2]], curvilinear: bool) -> Self {
        self.ati = Some((points.to_vec(), curvilinear));
        self
    }

    /// Switches to BELLHOP3D: `full_3d = true` traces rays in three dimensions, `false`
    /// runs the 2D model along each receiver bearing through the 3D environment (Nx2D).
    pub fn three_d(mut self, full_3d: bool) -> Self {
        self.three_d = Some(full_3d);
        self
    }

    /// Source x, y coordinates in metres (3D).
    pub fn source_xy(mut self, x: &[f64], y: &[f64]) -> Self {
        self.sx = x.to_vec();
        self.sy = y.to_vec();
        self
    }

    /// Receiver bearings in degrees (3D): receivers sit on these radials from the source.
    pub fn receiver_bearings(mut self, theta: &[f64]) -> Self {
        self.theta = theta.to_vec();
        self
    }

    /// `n` beam bearings equally spaced from `min` to `max` degrees (full 3D runs).
    pub fn bearing_fan(mut self, n: usize, min: f64, max: f64) -> Self {
        self.beta = Some((n, if n == 1 { vec![min] } else { vec![min, max] }));
        self
    }

    /// Rays of a 3D run are stopped beyond these distances from the source in x and y (m).
    pub fn ray_box_xy(mut self, x: f64, y: f64) -> Self {
        self.box_xy = Some((x, y));
        self
    }

    /// Bathymetry of a 3D run on a rectilinear grid: node coordinates `x`, `y` in metres
    /// and depths `z[ ix + nx * iy ]`.
    pub fn bathymetry_grid(mut self, x: &[f64], y: &[f64], z: &[f64], curvilinear: bool) -> Self {
        self.bty3 = Some((x.to_vec(), y.to_vec(), z.to_vec(), curvilinear));
        self
    }

    /// Altimetry of a 3D run, as for [`EnvBuilder::bathymetry_grid`].
    pub fn altimetry_grid(mut self, x: &[f64], y: &[f64], z: &[f64], curvilinear: bool) -> Self {
        self.ati3 = Some((x.to_vec(), y.to_vec(), z.to_vec(), curvilinear));
        self
    }

    /// The environment as the text of a BELLHOP `.env` file (without any auxiliary files).
    pub fn to_env_text(&self) -> Result<String> {
        let bad = |m: &str| BhError::fatal("EnvBuilder", m.to_string());
        let three_d = self.three_d.is_some();
        let (ssp_char, depth, top_depth) = match self.munk_depth {
            Some(d) => ('A', d, 0.0),
            None => {
                if self.ssp.len() < 2 {
                    return Err(bad("the sound speed profile needs at least two points (or use munk_profile)"));
                }
                let c = match self.ssp_kind {
                    SspKind::CLinear => 'C',
                    SspKind::N2Linear => 'N',
                    SspKind::Spline => 'S',
                    SspKind::Pchip => 'P',
                };
                (c, self.ssp[self.ssp.len() - 1].0, self.ssp[0].0)
            }
        };
        if self.sz.is_empty() || self.rz.is_empty() || self.rr.is_empty() {
            return Err(bad("source depths, receiver depths and receiver ranges must be given"));
        }
        let bc_char = |bc: &Bc| match bc {
            Bc::Vacuum => 'V',
            Bc::Rigid => 'R',
            Bc::HalfSpace { .. } => 'A',
            Bc::GrainSize(_) => 'G',
        };
        let hs_line = |t: &mut String, z: f64, bc: &Bc| {
            match bc {
                Bc::HalfSpace { cp, cs, rho, atten_p, atten_s } => {
                    let _ = writeln!(t, "{z} {cp} {cs} {rho} {atten_p} {atten_s} /");
                }
                Bc::GrainSize(mz) => {
                    let _ = writeln!(t, "{z} {mz} /");
                }
                _ => {}
            };
        };
        let list = |t: &mut String, n: usize, v: &[f64], scale: f64| {
            let _ = writeln!(t, "{n}");
            let s: Vec<String> = v.iter().map(|x| format!("{}", x / scale)).collect();
            let _ = writeln!(t, "{} /", s.join(" "));
        };

        let mut t = String::new();
        let _ = writeln!(t, "'{}'", self.title);
        let _ = writeln!(t, "{}", self.freq);
        let _ = writeln!(t, "1");
        // SSP type, top boundary condition, attenuation in dB per wavelength
        let _ = writeln!(t, "'{}{}W'", ssp_char, bc_char(&self.top));
        hs_line(&mut t, top_depth, &self.top);
        let _ = writeln!(t, "{} 0.0 {}", self.ssp.len().max(2), depth);
        if self.munk_depth.is_none() {
            for (z, c) in &self.ssp {
                let _ = writeln!(t, "{z} {c} 0.0 1.0 0.0 0.0 /");
            }
        }
        let _ = writeln!(t, "'{}' 0.0", bc_char(&self.bottom));
        hs_line(&mut t, depth, &self.bottom);
        if three_d {
            list(&mut t, self.sx.len(), &self.sx, 1000.0);
            list(&mut t, self.sy.len(), &self.sy, 1000.0);
        }
        list(&mut t, self.sz.len(), &self.sz, 1.0);
        list(&mut t, self.rz.len(), &self.rz, 1.0);
        list(&mut t, self.rr.len(), &self.rr, 1000.0);
        if three_d {
            list(&mut t, self.theta.len(), &self.theta, 1.0);
        }
        let run = match self.run {
            RunKind::Rays => 'R',
            RunKind::Eigenrays => 'E',
            RunKind::Arrivals => 'A',
            RunKind::CoherentTl => 'C',
            RunKind::SemiCoherentTl => 'S',
            RunKind::IncoherentTl => 'I',
        };
        let beam = match self.beam {
            BeamKind::Hat => 'G',
            BeamKind::HatRayCentered => 'g',
            BeamKind::Gaussian => 'B',
            BeamKind::GaussianRayCentered => 'b',
            BeamKind::SimpleGaussian => 'S',
        };
        let dim = match self.three_d {
            Some(true) => '3',
            _ => '2',
        };
        let _ = writeln!(t, "'{}{} {}R{}'", run, beam, if self.line_source { 'X' } else { 'R' }, dim);
        let fan = |t: &mut String, f: &Option<(usize, Vec<f64>)>, default: [f64; 2]| match f {
            Some((n, v)) => list(t, *n, v, 1.0),
            None => list(t, 0, &default, 1.0),
        };
        fan(&mut t, &self.alpha, [-80.0, 80.0]);
        if three_d {
            fan(&mut t, &self.beta, [-180.0, 180.0]);
        }
        let rmax = self.rr.iter().cloned().fold(0.0, f64::max);
        let box_z = self.box_z.unwrap_or(1.01 * depth.abs().max(top_depth.abs()) + 1.0);
        if three_d {
            let (bx, by) = self.box_xy.unwrap_or((1.01 * rmax + 1.0, 1.01 * rmax + 1.0));
            let _ = writeln!(t, "{} {} {} {}", self.step, bx / 1000.0, by / 1000.0, box_z);
        } else {
            let box_r = self.box_r.unwrap_or(1.01 * rmax + 1.0);
            let _ = writeln!(t, "{} {} {}", self.step, box_z, box_r / 1000.0);
        }
        Ok(t)
    }

    /// Checks the set-up and builds the environment.
    pub fn build(self) -> Result<Environment> {
        let text = self.to_env_text()?;
        let three_d = self.three_d.is_some();
        let mut env = Environment::from_env_text(&text, three_d)?;

        // positions given in metres went through kilometres in the text: restore them exactly
        let sorted = |v: &[f64]| {
            let mut s = v.to_vec();
            s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            s
        };
        if env.pos.rr.len() == self.rr.len() {
            env.pos.rr = sorted(&self.rr);
            let n = env.pos.rr.len();
            env.pos.delta_r = if n != 1 { (env.pos.rr[n - 1] - env.pos.rr[0]) / (n as f64 - 1.0) } else { 0.0 };
        }
        if three_d {
            if env.pos.sx.len() == self.sx.len() {
                env.pos.sx = sorted(&self.sx);
            }
            if env.pos.sy.len() == self.sy.len() {
                env.pos.sy = sorted(&self.sy);
            }
        }

        let kind = |curvilinear: bool, two_d: bool| -> [u8; 2] {
            match (curvilinear, two_d) {
                (true, _) => *b"CS",
                (false, true) => *b"LS",
                (false, false) => *b"RS",
            }
        };
        if three_d {
            if self.bty.is_some() || self.ati.is_some() {
                return Err(BhError::fatal("EnvBuilder", "a 3D run takes bathymetry_grid / altimetry_grid"));
            }
            let d3 = env.d3.as_mut().expect("3D environment");
            if let Some((x, y, z, c)) = self.bty3 {
                d3.bot = Bdry3D::from_grid(x, y, &z, kind(c, false), false)?;
            }
            if let Some((x, y, z, c)) = self.ati3 {
                d3.top = Bdry3D::from_grid(x, y, &z, kind(c, false), true)?;
            }
        } else {
            if self.bty3.is_some() || self.ati3.is_some() {
                return Err(BhError::fatal("EnvBuilder", "a 2D run takes bathymetry / altimetry"));
            }
            if let Some((p, c)) = self.bty {
                env.bot_bdry = Boundary::from_points(&p, None, kind(c, true), false)?;
            }
            if let Some((p, c)) = self.ati {
                env.top_bdry = Boundary::from_points(&p, None, kind(c, true), true)?;
            }
        }
        Ok(env)
    }
}
