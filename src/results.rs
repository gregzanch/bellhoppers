//! Results of a run.

use crate::arrivals::Arrival;
use num_complex::Complex32;

/// A traced ray (or eigenray).
#[derive(Debug, Clone)]
pub struct RayPath {
    /// Index of the source depth (and of the source x, y in 3D) this ray belongs to.
    pub isz: usize,
    pub isx: usize,
    pub isy: usize,
    /// Take-off declination angle (degrees); for 3D rays the azimuth is in `beta0`.
    pub alpha0: f64,
    pub beta0: f64,
    /// Ray points: ( r, z ) for the 2D model (`xyz[i][2]` unused, see `is_3d`), ( x, y, z ) in 3D.
    pub points: Vec<[f64; 3]>,
    pub is_3d: bool,
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
}

impl RayPath {
    /// The ( r, z ) points of a 2D ray.
    pub fn rz(&self) -> impl Iterator<Item = [f64; 2]> + '_ {
        self.points.iter().map(|p| [p[0], p[1]])
    }
}

/// A complex pressure field on the receiver grid.
///
/// The pressure is stored in single precision like the BELLHOP shade file, in the order
/// `[ source ][ bearing ][ depth ][ range ]` (a single bearing in 2D).
#[derive(Debug, Clone)]
pub struct Field {
    pub n_sx: usize,
    pub n_sy: usize,
    pub n_sz: usize,
    pub n_theta: usize,
    /// Receiver depths per range: `NRz` for a rectilinear grid, 1 for an irregular one.
    pub n_rz: usize,
    pub n_rr: usize,
    pub pressure: Vec<Complex32>,
}

impl Field {
    #[inline]
    pub fn index(&self, isrc: usize, itheta: usize, iz: usize, ir: usize) -> usize {
        ((isrc * self.n_theta + itheta) * self.n_rz + iz) * self.n_rr + ir
    }

    /// Complex pressure for source depth `isz`, receiver depth `iz` and range `ir` (2D layout).
    #[inline]
    pub fn p(&self, isz: usize, iz: usize, ir: usize) -> Complex32 {
        self.pressure[self.index(isz, 0, iz, ir)]
    }

    /// Complex pressure for the general (3D) layout; `isrc` counts sources as
    /// `( isx * n_sy + isy ) * n_sz + isz`.
    #[inline]
    pub fn p4(&self, isrc: usize, itheta: usize, iz: usize, ir: usize) -> Complex32 {
        self.pressure[self.index(isrc, itheta, iz, ir)]
    }

    /// Transmission loss in dB, `-20 log10 |p|`.
    #[inline]
    pub fn tl(&self, isz: usize, iz: usize, ir: usize) -> f32 {
        tl_db(self.p(isz, iz, ir))
    }

    /// The whole field as transmission loss (same ordering as `pressure`).
    pub fn tl_all(&self) -> Vec<f32> {
        self.pressure.iter().map(|&p| tl_db(p)).collect()
    }
}

/// Transmission loss in dB for a complex pressure (capped where the pressure vanishes).
#[inline]
pub fn tl_db(p: Complex32) -> f32 {
    let a = p.norm();
    if a > 0.0 && a.is_finite() {
        -20.0 * a.log10()
    } else {
        f32::INFINITY
    }
}

/// Arrivals for every source and receiver.
///
/// `arr[ index( .. ) ]` is the list of arrivals with amplitudes already scaled for
/// spreading and phases in degrees, exactly as BELLHOP writes them to the `.arr` file.
#[derive(Debug, Clone)]
pub struct Arrivals {
    pub n_sx: usize,
    pub n_sy: usize,
    pub n_sz: usize,
    pub n_theta: usize,
    pub n_rz: usize,
    pub n_rr: usize,
    pub arr: Vec<Vec<Arrival>>,
}

impl Arrivals {
    #[inline]
    pub fn index(&self, isrc: usize, itheta: usize, iz: usize, ir: usize) -> usize {
        ((isrc * self.n_theta + itheta) * self.n_rz + iz) * self.n_rr + ir
    }

    /// Arrivals for source depth `isz`, receiver depth `iz` and range `ir` (2D layout).
    pub fn get(&self, isz: usize, iz: usize, ir: usize) -> &[Arrival] {
        &self.arr[self.index(isz, 0, iz, ir)]
    }
}

/// What a run produces, depending on the run type.
#[derive(Debug, Clone)]
pub enum Output {
    /// Ray trace (`R`).
    Rays(Vec<RayPath>),
    /// Eigenrays (`E`).
    Eigenrays(Vec<RayPath>),
    /// Arrivals (`A` / `a`).
    Arrivals(Arrivals),
    /// Coherent, semi-coherent or incoherent pressure field (`C` / `S` / `I`).
    Field(Field),
}

impl Output {
    pub fn field(&self) -> Option<&Field> {
        match self {
            Output::Field(f) => Some(f),
            _ => None,
        }
    }
    pub fn rays(&self) -> Option<&[RayPath]> {
        match self {
            Output::Rays(r) | Output::Eigenrays(r) => Some(r),
            _ => None,
        }
    }
    pub fn arrivals(&self) -> Option<&Arrivals> {
        match self {
            Output::Arrivals(a) => Some(a),
            _ => None,
        }
    }
}
