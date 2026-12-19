//! Sound speed profiles (`sspModBell`): storage and fast evaluation of the sound speed and
//! its derivatives.
//!
//! BELLHOP keeps the index of the "current" SSP segment in global variables and only
//! searches for a new segment when the evaluation point leaves it.  That makes the segment
//! index depend on the path taken (a point exactly on an interface stays in the segment the
//! ray came from), which the stepping logic relies on.  Here the same state lives in an
//! explicit [`SspSeg`] that every ray carries, which is what makes the tracer thread-safe.

use crate::error::{BhError, Result};
use crate::math::{csqrt, rdiv, C64};
use crate::spline::{cspline, pchip, spline_all};

/// Indices (0-based) of the SSP segment the ray is currently in.
#[derive(Debug, Clone, Copy, Default)]
pub struct SspSeg {
    pub r: usize,
    pub x: usize,
    pub y: usize,
    pub z: usize,
    /// Set when the evaluation point left the region where a range-dependent SSP is defined
    /// (a fatal error in the original code).
    pub outside: bool,
}

/// Sound speed and derivatives at a point of the (r, z) plane.
#[derive(Debug, Clone, Copy, Default)]
pub struct SspVal2 {
    pub c: f64,
    pub cimag: f64,
    pub gradc: [f64; 2],
    pub crr: f64,
    pub crz: f64,
    pub czz: f64,
    pub rho: f64,
}

/// Sound speed and derivatives at a point in (x, y, z).
#[derive(Debug, Clone, Copy, Default)]
pub struct SspVal3 {
    pub c: f64,
    pub cimag: f64,
    pub gradc: [f64; 3],
    pub cxx: f64,
    pub cyy: f64,
    pub czz: f64,
    pub cxy: f64,
    pub cxz: f64,
    pub cyz: f64,
    pub rho: f64,
}

/// A sound speed profile.
///
/// `kind` is the BELLHOP option letter: `N` n²-linear, `C` c-linear, `P` PCHIP, `S` cubic
/// spline, `Q` quadrilateral (range dependent, 2D), `H` hexahedral (3D), `A` analytic.
#[derive(Debug, Clone)]
pub struct Ssp {
    pub kind: u8,
    pub atten_unit: [u8; 2],
    pub npts: usize,
    pub z: Vec<f64>,
    pub rho: Vec<f64>,
    pub c: Vec<C64>,
    pub cz: Vec<C64>,
    pub n2: Vec<C64>,
    pub n2z: Vec<C64>,
    pub c_spline: Vec<[C64; 4]>,
    pub c_coef: Vec<[C64; 4]>,
    // Quad (2D, range dependent): c_mat[ iz + nz_mat * ir ]
    pub nr: usize,
    pub seg_r: Vec<f64>,
    pub c_mat: Vec<f64>,
    pub cz_mat: Vec<f64>,
    // Hexahedral (3D): c_mat3[ ix + nx * ( iy + ny * iz ) ]
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
    pub seg_x: Vec<f64>,
    pub seg_y: Vec<f64>,
    pub seg_z: Vec<f64>,
    pub c_mat3: Vec<f64>,
    pub cz_mat3: Vec<f64>,
}

impl Ssp {
    /// Builds a depth-dependent profile from nodes `z`, complex sound speeds `c` and densities `rho`.
    pub fn from_profile(kind: u8, atten_unit: [u8; 2], z: Vec<f64>, c: Vec<C64>, rho: Vec<f64>) -> Result<Ssp> {
        let npts = z.len();
        if kind != b'A' && npts < 2 {
            return Err(BhError::fatal("ReadSSP", "The SSP must have at least 2 points"));
        }
        if c.len() != npts || rho.len() != npts {
            return Err(BhError::fatal("ReadSSP", "SSP vectors have inconsistent lengths"));
        }
        for i in 1..npts {
            if z[i] <= z[i - 1] {
                return Err(BhError::fatal("ReadSSP", "The depths in the SSP must be monotone increasing"));
            }
        }
        let zero = C64::new(0.0, 0.0);
        let mut ssp = Ssp {
            kind,
            atten_unit,
            npts,
            z,
            rho,
            c,
            cz: vec![zero; npts.max(1)],
            n2: Vec::new(),
            n2z: Vec::new(),
            c_spline: Vec::new(),
            c_coef: Vec::new(),
            nr: 0,
            seg_r: Vec::new(),
            c_mat: Vec::new(),
            cz_mat: Vec::new(),
            nx: 0,
            ny: 0,
            nz: npts,
            seg_x: Vec::new(),
            seg_y: Vec::new(),
            seg_z: Vec::new(),
            c_mat3: Vec::new(),
            cz_mat3: Vec::new(),
        };
        for i in 1..npts {
            ssp.cz[i - 1] = (ssp.c[i] - ssp.c[i - 1]) / (ssp.z[i] - ssp.z[i - 1]);
        }
        match kind {
            b'N' => {
                ssp.n2 = ssp.c.iter().map(|c| rdiv(1.0, c * c)).collect();
                ssp.n2z = vec![zero; npts];
                for i in 1..npts {
                    ssp.n2z[i - 1] = (ssp.n2[i] - ssp.n2[i - 1]) / (ssp.z[i] - ssp.z[i - 1]);
                }
            }
            b'P' => {
                ssp.c_coef = pchip(&ssp.z, &ssp.c, npts);
            }
            b'S' => {
                let mut cs = vec![[zero; 4]; npts];
                for i in 0..npts {
                    cs[i][0] = ssp.c[i];
                }
                cspline(&ssp.z, &mut cs, npts, 0, 0);
                ssp.c_spline = cs;
            }
            b'C' | b'Q' | b'H' | b'A' => {}
            _ => return Err(BhError::fatal("ReadTopOpt", "Unknown option for SSP approximation")),
        }
        Ok(ssp)
    }

    /// The analytic (Munk) profile option: only the depth extent is stored.
    pub fn analytic(atten_unit: [u8; 2], depth: f64) -> Ssp {
        let one = C64::new(1500.0, 0.0);
        let mut s = Ssp::from_profile(b'A', atten_unit, vec![0.0, depth], vec![one, one], vec![1.0, 1.0]).unwrap();
        s.kind = b'A';
        s
    }

    /// Attach the range-dependent sound speed matrix of the `Q` option.
    /// `ranges` are in metres; `c_mat[iz][ir]` has one row per SSP depth.
    pub fn set_quad(&mut self, ranges: Vec<f64>, c_rows: &[Vec<f64>]) -> Result<()> {
        let nr = ranges.len();
        if nr < 2 {
            return Err(BhError::fatal("sspMod: Quad", "You must have a least two profiles in your 2D SSP field"));
        }
        if c_rows.len() != self.npts || c_rows.iter().any(|r| r.len() != nr) {
            return Err(BhError::fatal("sspMod: Quad", "SSP matrix does not match the number of depths and ranges"));
        }
        let nz = self.npts;
        let mut c_mat = vec![0.0; nz * nr];
        let mut cz_mat = vec![0.0; nz * nr];
        for ir in 0..nr {
            for iz in 0..nz {
                c_mat[iz + nz * ir] = c_rows[iz][ir];
            }
            for iz in 1..nz {
                cz_mat[iz - 1 + nz * ir] = (c_rows[iz][ir] - c_rows[iz - 1][ir]) / (self.z[iz] - self.z[iz - 1]);
            }
        }
        self.nr = nr;
        self.seg_r = ranges;
        self.c_mat = c_mat;
        self.cz_mat = cz_mat;
        self.nz = nz;
        Ok(())
    }

    /// Attach the 3D sound speed matrix of the `H` option. Coordinates in metres;
    /// `c[ix + nx * ( iy + ny * iz )]`.
    pub fn set_hex(&mut self, x: Vec<f64>, y: Vec<f64>, z: Vec<f64>, c: Vec<f64>) -> Result<()> {
        let (nx, ny, nz) = (x.len(), y.len(), z.len());
        if nx < 2 || ny < 2 || nz < 2 {
            return Err(BhError::fatal(
                "READIN: Hexahedral",
                "You must have a least two points in x, y, z directions in your 3D SSP field",
            ));
        }
        if c.len() != nx * ny * nz {
            return Err(BhError::fatal("sspMod: Hexahedral", "SSP matrix has the wrong size"));
        }
        let mut cz = vec![0.0; nx * ny * nz];
        for iz in 1..nz {
            for iy in 0..ny {
                for ix in 0..nx {
                    let a = ix + nx * (iy + ny * iz);
                    let b = ix + nx * (iy + ny * (iz - 1));
                    cz[b] = (c[a] - c[b]) / (z[iz] - z[iz - 1]);
                }
            }
        }
        // the depths of the matrix over-ride the depths read from the environmental file,
        // while c and rho of the 1D profile are still used for attenuation and density
        let zero = C64::new(0.0, 0.0);
        let need = nz.max(self.npts) + 1;
        self.c.resize(need, zero);
        self.rho.resize(need, 0.0);
        self.cz.resize(need, zero);
        self.npts = nz;
        self.z = z.clone();
        self.nx = nx;
        self.ny = ny;
        self.nz = nz;
        self.seg_x = x;
        self.seg_y = y;
        self.seg_z = z;
        self.c_mat3 = c;
        self.cz_mat3 = cz;
        Ok(())
    }

    /// `GetSegz`: update the depth segment if `z` left the current one.
    #[inline(always)]
    fn get_segz(&self, z: f64, iseg: &mut usize) {
        let i = *iseg;
        if z < self.z[i] || z > self.z[i + 1] {
            let cnt = self.z[..self.npts].partition_point(|&e| e < z); // MAXLOC( z, z < x )
            if cnt > 0 && cnt < self.npts {
                *iseg = cnt - 1;
            }
        }
    }

    #[inline(always)]
    fn rho_lin(&self, z: f64, i: usize) -> f64 {
        let w = (z - self.z[i]) / (self.z[i + 1] - self.z[i]);
        (1.0 - w) * self.rho[i] + w * self.rho[i + 1]
    }

    /// `EvaluateSSP`: sound speed and derivatives at `x = ( r, z )`.
    #[inline]
    pub fn eval2(&self, x: [f64; 2], seg: &mut SspSeg) -> SspVal2 {
        match self.kind {
            b'C' => {
                self.get_segz(x[1], &mut seg.z);
                let i = seg.z;
                let cc = self.c[i] + (x[1] - self.z[i]) * self.cz[i];
                SspVal2 {
                    c: cc.re,
                    cimag: cc.im,
                    gradc: [0.0, self.cz[i].re],
                    crr: 0.0,
                    crz: 0.0,
                    czz: 0.0,
                    rho: self.rho_lin(x[1], i),
                }
            }
            b'N' => {
                self.get_segz(x[1], &mut seg.z);
                let i = seg.z;
                let w = (x[1] - self.z[i]) / (self.z[i + 1] - self.z[i]);
                let cc = rdiv(1.0, csqrt((1.0 - w) * self.n2[i] + w * self.n2[i + 1]));
                let c = cc.re;
                let gz = -0.5 * c * c * c * self.n2z[i].re;
                SspVal2 {
                    c,
                    cimag: cc.im,
                    gradc: [0.0, gz],
                    crr: 0.0,
                    crz: 0.0,
                    czz: 3.0 * gz * gz / c,
                    rho: (1.0 - w) * self.rho[i] + w * self.rho[i + 1],
                }
            }
            b'P' => {
                self.get_segz(x[1], &mut seg.z);
                let i = seg.z;
                let xt = x[1] - self.z[i];
                let k = &self.c_coef[i];
                let cc = k[0] + (k[1] + (k[2] + k[3] * xt) * xt) * xt;
                let gz = (k[1] + (2.0 * k[2] + 3.0 * k[3] * xt) * xt).re;
                let czz = (2.0 * k[2] + 6.0 * k[3] * xt).re;
                SspVal2 { c: cc.re, cimag: cc.im, gradc: [0.0, gz], crr: 0.0, crz: 0.0, czz, rho: self.rho_lin(x[1], i) }
            }
            b'S' => {
                self.get_segz(x[1], &mut seg.z);
                let i = seg.z;
                let h = x[1] - self.z[i];
                let (f, fx, fxx) = spline_all(&self.c_spline[i], h);
                SspVal2 { c: f.re, cimag: f.im, gradc: [0.0, fx.re], crr: 0.0, crz: 0.0, czz: fxx.re, rho: self.rho_lin(x[1], i) }
            }
            b'Q' => self.quad(x, seg),
            b'H' => {
                let v = self.hexahedral([0.0, 0.0, x[1]], seg);
                SspVal2 { c: v.c, cimag: v.cimag, gradc: [0.0, v.gradc[2]], crr: 0.0, crz: 0.0, czz: v.czz, rho: v.rho }
            }
            _ => analytic(x, seg),
        }
    }

    /// `Quad`: bilinear quadrilateral interpolation of a range-dependent SSP.
    #[inline]
    fn quad(&self, x: [f64; 2], seg: &mut SspSeg) -> SspVal2 {
        let npts = self.npts;
        // check depth-layer contains x( 2 ) in [ z( iSegz ), z( iSegz + 1 ) ]
        if x[1] < self.z[seg.z] || x[1] > self.z[seg.z + 1] {
            // first node (beyond the first) that lies below the point
            let k = 1 + self.z[1..npts].partition_point(|&e| e <= x[1]);
            if k < npts {
                seg.z = k - 1;
            }
        }

        // Check that x is inside the box where the sound speed is defined
        if x[0] < self.seg_r[0] || x[0] > self.seg_r[self.nr - 1] {
            seg.outside = true;
        }

        // check range-segment contains x( 1 ) in [ r( iSegr ), r( iSegr + 1 ) )
        if x[0] < self.seg_r[seg.r] || x[0] >= self.seg_r[seg.r + 1] {
            let k = 1 + self.seg_r[1..self.nr].partition_point(|&e| e <= x[0]);
            if k < self.nr {
                seg.r = k - 1;
            }
        }
        let (iz, ir) = (seg.z, seg.r);
        let nz = self.nz;

        // for this depth, x( 2 ), get the sound speed at both ends of the segment
        let cz1 = self.cz_mat[iz + nz * ir];
        let cz2 = self.cz_mat[iz + nz * (ir + 1)];

        let mut s2 = x[1] - self.z[iz];
        let delta_z = self.z[iz + 1] - self.z[iz];

        let c1 = self.c_mat[iz + nz * ir] + s2 * cz1;
        let c2 = self.c_mat[iz + nz * (ir + 1)] + s2 * cz2;

        // s1 = proportional distance of x( 1 ) in range
        let delta_r = self.seg_r[ir + 1] - self.seg_r[ir];
        let s1 = ((x[0] - self.seg_r[ir]) / delta_r).min(1.0).max(0.0); // piecewise constant extrapolation

        let c = (1.0 - s1) * c1 + s1 * c2;

        // volume attenuation is taken from the single c(z) profile
        s2 /= delta_z;
        let cimag = ((1.0 - s2) * self.c[iz] + s2 * self.c[iz + 1]).im;

        let cz = (1.0 - s1) * cz1 + s1 * cz2;
        let cr = (c2 - c1) / delta_r;
        let crz = (cz2 - cz1) / delta_r;

        SspVal2 { c, cimag, gradc: [cr, cz], crr: 0.0, crz, czz: 0.0, rho: self.rho_lin(x[1], iz) }
    }

    /// `EvaluateSSP3D`: sound speed and derivatives at `x = ( x, y, z )`.
    #[inline]
    pub fn eval3(&self, x: [f64; 3], seg: &mut SspSeg) -> SspVal3 {
        match self.kind {
            b'H' => self.hexahedral(x, seg),
            b'A' => analytic3d(x, seg),
            _ => {
                let v = self.eval2([0.0, x[2]], seg);
                SspVal3 {
                    c: v.c,
                    cimag: v.cimag,
                    gradc: [0.0, 0.0, v.gradc[1]],
                    cxx: 0.0,
                    cyy: 0.0,
                    czz: v.czz,
                    cxy: 0.0,
                    cxz: 0.0,
                    cyz: 0.0,
                    rho: v.rho,
                }
            }
        }
    }

    /// `EvaluateSSP2D`: a 2D slice of the 3D SSP along the radial `tradial` from the source `xs`.
    #[inline]
    pub fn eval2_radial(&self, x2d: [f64; 2], xs: [f64; 3], tradial: [f64; 2], seg: &mut SspSeg) -> SspVal2 {
        let x = [xs[0] + x2d[0] * tradial[0], xs[1] + x2d[0] * tradial[1], x2d[1]];
        let v = self.eval3(x, seg);
        SspVal2 {
            c: v.c,
            cimag: v.cimag,
            gradc: [tradial[0] * v.gradc[0] + tradial[1] * v.gradc[1], v.gradc[2]],
            crz: tradial[0] * v.cxz + tradial[1] * v.cyz,
            crr: v.cxx * tradial[0] * tradial[0] + 2.0 * v.cxy * tradial[0] * tradial[1] + v.cyy * tradial[1] * tradial[1],
            czz: v.czz,
            rho: v.rho,
        }
    }

    /// `Hexahedral`: trilinear interpolation of a 3D SSP given on a rectilinear grid.
    #[inline]
    fn hexahedral(&self, x: [f64; 3], seg: &mut SspSeg) -> SspVal3 {
        let (nx, ny, nz) = (self.nx, self.ny, self.nz);
        if x[0] < self.seg_x[0] || x[0] > self.seg_x[nx - 1] || x[1] < self.seg_y[0] || x[1] > self.seg_y[ny - 1] {
            seg.outside = true;
        }

        if x[0] < self.seg_x[seg.x] || x[0] >= self.seg_x[seg.x + 1] {
            let cnt = self.seg_x.partition_point(|&e| e < x[0]);
            if cnt > 0 && cnt < nx {
                seg.x = cnt - 1;
            }
        }
        if x[1] < self.seg_y[seg.y] || x[1] >= self.seg_y[seg.y + 1] {
            let cnt = self.seg_y.partition_point(|&e| e < x[1]);
            if cnt > 0 && cnt < ny {
                seg.y = cnt - 1;
            }
        }
        if x[2] < self.seg_z[seg.z] || x[2] > self.seg_z[seg.z + 1] {
            let cnt = self.seg_z.partition_point(|&e| e < x[2]);
            if cnt > 0 && cnt < nz {
                seg.z = cnt - 1;
            }
        }
        let (ix, iy, iz) = (seg.x, seg.y, seg.z);
        let idx = |i: usize, j: usize, k: usize| i + nx * (j + ny * k);

        // cz at the corners of the current rectangle
        let cz11 = self.cz_mat3[idx(ix, iy, iz)];
        let cz12 = self.cz_mat3[idx(ix + 1, iy, iz)];
        let cz21 = self.cz_mat3[idx(ix, iy + 1, iz)];
        let cz22 = self.cz_mat3[idx(ix + 1, iy + 1, iz)];

        // for this depth, x( 3 ) get the sound speed at the corners of the current rectangle
        let mut s3 = x[2] - self.seg_z[iz];
        let c11 = self.c_mat3[idx(ix, iy, iz)] + s3 * cz11;
        let c21 = self.c_mat3[idx(ix + 1, iy, iz)] + s3 * cz12;
        let c12 = self.c_mat3[idx(ix, iy + 1, iz)] + s3 * cz21;
        let c22 = self.c_mat3[idx(ix + 1, iy + 1, iz)] + s3 * cz22;

        let dx = self.seg_x[ix + 1] - self.seg_x[ix];
        let dy = self.seg_y[iy + 1] - self.seg_y[iy];
        let s1 = ((x[0] - self.seg_x[ix]) / dx).min(1.0).max(0.0);
        let s2 = ((x[1] - self.seg_y[iy]) / dy).min(1.0).max(0.0);

        // interpolate the soundspeed in the x direction, at the two endpoints in y
        let c1 = c11 + s1 * (c21 - c11);
        let c2 = c12 + s1 * (c22 - c12);
        let cy = (c2 - c1) / dy;

        // interpolate the soundspeed in the y direction, at the two endpoints in x
        let c1 = c11 + s2 * (c12 - c11);
        let c2 = c21 + s2 * (c22 - c21);
        let c = c1 + s1 * (c2 - c1);

        // volume attenuation is taken from the single c(z) profile
        s3 /= self.z[iz + 1] - self.z[iz];
        let cimag = ((1.0 - s3) * self.c[iz] + s3 * self.c[iz + 1]).im;

        let cx = (c2 - c1) / dx;

        // same thing on cz
        let cz1 = cz11 + s2 * (cz21 - cz11);
        let cz2 = cz12 + s2 * (cz22 - cz12);
        let cz = cz1 + s1 * (cz2 - cz1);

        let w = (x[2] - self.z[iz]) / (self.z[iz + 1] - self.z[iz]);
        let rho = (1.0 - w) * self.rho[iz] + w * self.rho[iz + 1];

        SspVal3 { c, cimag, gradc: [cx, cy, cz], cxx: 0.0, cyy: 0.0, czz: 0.0, cxy: 0.0, cxz: 0.0, cyz: 0.0, rho }
    }
}

/// `Analytic`: the Munk profile.
#[inline]
fn analytic(x: [f64; 2], seg: &mut SspSeg) -> SspVal2 {
    seg.z = 0;
    let c0 = 1500.0;
    let k = 0.00737_f32 as f64;
    let xt = 2.0 * (x[1] - 1300.0) / 1300.0;
    let dxtdz = (2.0_f32 / 1300.0_f32) as f64; // single precision constant in the original
    let e = (-xt).exp();
    SspVal2 {
        c: c0 * (1.0 + k * (xt - 1.0 + e)),
        cimag: 0.0,
        gradc: [0.0, c0 * k * (1.0 - e) * dxtdz],
        crr: 0.0,
        crz: 0.0,
        czz: c0 * k * e * dxtdz * dxtdz,
        rho: 1.0,
    }
}

/// `Analytic3D`: a Munk profile whose perturbation grows with y.
#[inline]
fn analytic3d(x: [f64; 3], seg: &mut SspSeg) -> SspVal3 {
    seg.z = 0;
    let c0 = 1500.0;
    let epsilon = (0.00737_f32 as f64) + x[1] / 100000.0 * (0.003_f32 as f64);
    let epsilon_y = (0.003_f32 / 100000.0_f32) as f64;
    let w = 2.0 * (x[2] - 1300.0) / 1300.0;
    let wz = (2.0_f32 / 1300.0_f32) as f64;
    let e = (-w).exp();
    SspVal3 {
        c: c0 * (1.0 + epsilon * (w - 1.0 + e)),
        cimag: 0.0,
        gradc: [0.0, c0 * epsilon_y * (w - 1.0 + e), c0 * epsilon * (1.0 - e) * wz],
        cxx: 0.0,
        cyy: 0.0,
        czz: c0 * epsilon * e * wz * wz,
        cxy: 0.0,
        cxz: 0.0,
        cyz: c0 * epsilon_y * (1.0 - e) * wz,
        rho: 1.0,
    }
}
