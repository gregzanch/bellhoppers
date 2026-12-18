//! Altimetry and bathymetry for BELLHOP3D (`bdry3DMod`): a rectilinear grid of depths, each
//! rectangle split into two triangles.

use crate::atten::grain_size_to_geoacoustic;
use crate::error::{BhError, Result};
use crate::ldio::LdReader;
use crate::math::{monotonic, norm2, subtab_f64, C64};
use std::path::Path;

/// Large number used for domain termination when no altimetry/bathymetry is given
/// (a single precision literal in the original).
pub const BIG: f64 = 1.0e25_f32 as f64;

/// One node of a 3D boundary (`BdryPt`); the per-rectangle data is stored with the node at
/// its lowest x, y corner.
#[derive(Debug, Clone, Copy, Default)]
pub struct BdryPt3 {
    pub x: [f64; 3],
    /// Outward-pointing unit normals of the two triangles of the rectangle.
    pub n1: [f64; 3],
    pub n2: [f64; 3],
    /// Normal at the node (for the curvilinear option).
    pub noden: [f64; 3],
    pub noden_unscaled: [f64; 3],
    pub z_xx: f64,
    pub z_xy: f64,
    pub z_yy: f64,
    pub phi_xx: f64,
    pub phi_xy: f64,
    pub phi_yy: f64,
    pub kappa_xx: f64,
    pub kappa_xy: f64,
    pub kappa_yy: f64,
    /// Bottom province (1-based, 0 when not given).
    pub province: usize,
}

/// Geoacoustic properties of a bottom province (`HSInfo2`).
#[derive(Debug, Clone, Copy, Default)]
pub struct Province {
    pub alpha_r: f64,
    pub alpha_i: f64,
    pub beta_r: f64,
    pub beta_i: f64,
    pub cp: C64,
    pub cs: C64,
    pub rho: f64,
    pub vr: f64,
    pub alpha2_f: f64,
}

/// A 3D boundary.
#[derive(Debug, Clone, Default)]
pub struct Bdry3D {
    /// `atiType` / `btyType`: `R` (piecewise flat) or `C` (curvilinear), then `S` / `L`.
    pub kind: [u8; 2],
    pub nx: usize,
    pub ny: usize,
    /// Node coordinates in metres.
    pub gx: Vec<f64>,
    pub gy: Vec<f64>,
    /// `pts[ ix + nx * iy ]`
    pub pts: Vec<BdryPt3>,
    pub provinces: Vec<Province>,
    pub is_top: bool,
}

impl Bdry3D {
    #[inline(always)]
    pub fn at(&self, ix: usize, iy: usize) -> &BdryPt3 {
        &self.pts[ix + self.nx * iy]
    }

    /// No altimetry / bathymetry given: a flat boundary at `depth`.
    pub fn flat(depth: f64, is_top: bool) -> Bdry3D {
        let nz = if is_top { -1.0 } else { 1.0 };
        let mut pts = vec![BdryPt3::default(); 4];
        for (k, p) in pts.iter_mut().enumerate() {
            let (ix, iy) = (k % 2, k / 2);
            p.x = [if ix == 0 { -BIG } else { BIG }, if iy == 0 { -BIG } else { BIG }, depth];
            p.n1 = [0.0, 0.0, nz];
            p.n2 = [0.0, 0.0, nz];
        }
        Bdry3D {
            kind: if is_top { *b"RS" } else { *b"R " },
            nx: 2,
            ny: 2,
            gx: vec![-BIG, BIG],
            gy: vec![-BIG, BIG],
            pts,
            provinces: Vec::new(),
            is_top,
        }
    }

    /// Builds a boundary from node coordinates (metres) and depths `z[ ix + nx * iy ]`.
    pub fn from_grid(gx: Vec<f64>, gy: Vec<f64>, z: &[f64], kind: [u8; 2], is_top: bool) -> Result<Bdry3D> {
        let which = if is_top { "BELLHOP3D:ReadATI3D" } else { "BELLHOP3D:ReadBTY3D" };
        let what = if is_top { "Altimetry" } else { "Bathymetry" };
        let (nx, ny) = (gx.len(), gy.len());
        if nx < 2 || ny < 2 || z.len() != nx * ny {
            return Err(BhError::fatal(which, format!("{what} needs at least 2 x 2 points and one depth per node")));
        }
        let mut pts = vec![BdryPt3::default(); nx * ny];
        for iy in 0..ny {
            for ix in 0..nx {
                pts[ix + nx * iy].x = [gx[ix], gy[iy], z[ix + nx * iy]];
            }
        }
        let mut b = Bdry3D { kind, nx, ny, gx, gy, pts, provinces: Vec::new(), is_top };
        b.compute_tangent_normal();
        if !monotonic(&b.gx) {
            return Err(BhError::fatal(which, format!("{what} x-coordinates are not monotonically increasing")));
        }
        if !monotonic(&b.gy) {
            return Err(BhError::fatal(which, format!("{what} y-coordinates are not monotonically increasing")));
        }
        Ok(b)
    }

    /// `ReadATI3D` / `ReadBTY3D`: reads a 3D altimetry or bathymetry file.
    pub fn from_file(path: &Path, is_top: bool, bc: u8) -> Result<Bdry3D> {
        let which = if is_top { "ReadATI3D" } else { "ReadBTY3D" };
        let what = if is_top { "altimetry" } else { "bathymetry" };
        let mut rd = LdReader::from_file(path)
            .map_err(|_| BhError::fatal(which, format!("Unable to open {what} file {}", path.display())))?;
        let mut kind = [b' '; 2];
        rd.record().chars(&mut kind)?;
        if !matches!(kind[0], b'R' | b'C') || !matches!(kind[1], b'S' | b' ' | b'L') {
            return Err(BhError::fatal(which, format!("Unknown option for selecting {what} interpolation")));
        }

        let mut read_axis = |rd: &mut LdReader| -> Result<Vec<f64>> {
            let mut n = 0usize;
            rd.record().usize(&mut n)?;
            if n < 2 {
                return Err(BhError::fatal(which, format!("The {what} needs at least two points in x and y")));
            }
            let mut v = vec![0.0; n.max(3)];
            v[2] = -999.9_f32 as f64;
            rd.record().f64_slice(&mut v[..n])?;
            subtab_f64(&mut v, n);
            v.truncate(n);
            for e in v.iter_mut() {
                *e *= 1000.0; // convert km to m
            }
            Ok(v)
        };
        let gx = read_axis(&mut rd)?;
        let gy = read_axis(&mut rd)?;
        let (nx, ny) = (gx.len(), gy.len());

        let mut z = vec![0.0; nx * ny];
        for iy in 0..ny {
            rd.record().f64_slice(&mut z[nx * iy..nx * (iy + 1)])?; // read a row of depths
        }
        let mut b = Bdry3D::from_grid(gx, gy, &z, kind, is_top)?;

        // Optionally read in bottom province info
        if !is_top && kind[1] == b'L' {
            for iy in 0..ny {
                let mut row = vec![0.0; nx];
                rd.record().f64_slice(&mut row)?;
                for ix in 0..nx {
                    b.pts[ix + nx * iy].province = if row[ix] >= 1.0 { row[ix] as usize } else { 0 };
                }
            }
            match bc {
                b'A' | b'G' => {
                    let mut nprov = 0usize;
                    rd.record().usize(&mut nprov)?;
                    for _ in 0..nprov {
                        let mut p = Province::default();
                        if bc == b'A' {
                            let mut rec = rd.record();
                            rec.f64(&mut p.alpha_r)?;
                            rec.f64(&mut p.beta_r)?;
                            rec.f64(&mut p.rho)?;
                            rec.f64(&mut p.alpha_i)?;
                            rec.f64(&mut p.beta_i)?;
                        } else {
                            let mut mz = 0.0;
                            rd.record().f64(&mut mz)?;
                            if !(-1.0..=9.0).contains(&mz) {
                                return Err(BhError::fatal(
                                    "BELLHOP3D:ReadBTY3D",
                                    "Grain size Mz is outside the supported interval of [-1, 9]",
                                ));
                            }
                            let (vr, rhor, alpha2_f) = grain_size_to_geoacoustic(mz);
                            p.vr = vr;
                            p.rho = rhor;
                            p.alpha2_f = alpha2_f;
                        }
                        b.provinces.push(p);
                    }
                    if b.pts.iter().any(|p| p.province > nprov || p.province < 1) {
                        return Err(BhError::fatal(
                            "BELLHOP3D: ReadBTY3D",
                            "Matrix of provinces contains indices for which province is undefined",
                        ));
                    }
                }
                b'F' => {
                    return Err(BhError::fatal("BELLHOP3D: ReadBTY3D", "Tabulated reflection coefficient not currently implemented"));
                }
                _ => {}
            }
        }
        Ok(b)
    }

    /// `ComputeBdryTangentNormal`: triangle normals, node normals and curvatures.
    pub fn compute_tangent_normal(&mut self) {
        let (nx, ny) = (self.nx, self.ny);
        let is_top = self.is_top;
        let idx = |ix: usize, iy: usize| ix + nx * iy;

        // normals on triangle faces
        for ix in 0..nx - 1 {
            for iy in 0..ny - 1 {
                // coordinates of corner nodes, moving counter-clockwise around the rectangle
                let p1 = self.pts[idx(ix, iy)].x;
                let p2 = self.pts[idx(ix + 1, iy)].x;
                let p3 = self.pts[idx(ix + 1, iy + 1)].x;
                let p4 = self.pts[idx(ix, iy + 1)].x;
                let tri = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
                    let u = [a[0] - p1[0], a[1] - p1[1], a[2] - p1[2]];
                    let v = [b[0] - p1[0], b[1] - p1[1], b[2] - p1[2]];
                    // normal vector is the cross-product of the edge tangents
                    let mut n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                    if is_top {
                        n = [-n[0], -n[1], -n[2]];
                    }
                    let l = norm2(&n);
                    [n[0] / l, n[1] / l, n[2] / l]
                };
                let n1 = tri(p2, p3);
                let n2 = tri(p3, p4);
                let p = &mut self.pts[idx(ix, iy)];
                p.n1 = n1;
                p.n2 = n2;
            }
        }

        // normals at nodes: forward, centered, or backward difference formulas
        for ix in 0..nx {
            for iy in 0..ny {
                let x = |i: usize, j: usize| self.pts[idx(i, j)].x;
                let mx = if ix == 0 {
                    (x(ix + 1, iy)[2] - x(ix, iy)[2]) / (x(ix + 1, iy)[0] - x(ix, iy)[0])
                } else if ix == nx - 1 {
                    (x(ix, iy)[2] - x(ix - 1, iy)[2]) / (x(ix, iy)[0] - x(ix - 1, iy)[0])
                } else {
                    (x(ix + 1, iy)[2] - x(ix - 1, iy)[2]) / (x(ix + 1, iy)[0] - x(ix - 1, iy)[0])
                };
                let my = if iy == 0 {
                    (x(ix, iy + 1)[2] - x(ix, iy)[2]) / (x(ix, iy + 1)[1] - x(ix, iy)[1])
                } else if iy == ny - 1 {
                    (x(ix, iy)[2] - x(ix, iy - 1)[2]) / (x(ix, iy)[1] - x(ix, iy - 1)[1])
                } else {
                    (x(ix, iy + 1)[2] - x(ix, iy - 1)[2]) / (x(ix, iy + 1)[1] - x(ix, iy - 1)[1])
                };
                let n = [-mx, -my, 1.0]; // this a normal to the surface

                let mut phi = None;
                if ix < nx - 1 && iy < ny - 1 {
                    let a = x(ix + 1, iy + 1);
                    let b = x(ix, iy);
                    let mut tvec = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
                    let len = (tvec[0] * tvec[0] + tvec[1] * tvec[1]).sqrt();
                    tvec = [tvec[0] / len, tvec[1] / len, tvec[2] / len];
                    phi = Some((n[2].atan2(n[0]), n[2].atan2(n[0] * tvec[0] + n[1] * tvec[1]), n[2].atan2(n[1])));
                }
                let l = norm2(&n);
                let p = &mut self.pts[idx(ix, iy)];
                if let Some((pxx, pxy, pyy)) = phi {
                    p.phi_xx = pxx;
                    p.phi_xy = pxy;
                    p.phi_yy = pyy;
                }
                p.noden_unscaled = n;
                p.noden = [n[0] / l, n[1] / l, n[2] / l];
            }
        }

        if self.kind[0] == b'C' {
            // curvilinear option: curvatures in each segment
            // - sign below because the node normal = ( -mx, -my, 1 )
            for ix in 0..nx - 1 {
                for iy in 0..ny - 1 {
                    let p = self.pts[idx(ix, iy)];
                    let px = self.pts[idx(ix + 1, iy)];
                    let py = self.pts[idx(ix, iy + 1)];
                    let mut o = p;

                    o.z_xx = -(px.noden_unscaled[0] - p.noden_unscaled[0]) / (px.x[0] - p.x[0]);
                    let tvec = [px.x[0] - p.x[0], px.x[1] - p.x[1], px.x[2] - p.x[2]];
                    let len = (tvec[0] * tvec[0] + tvec[2] * tvec[2]).sqrt();
                    o.kappa_xx = (px.phi_xx - p.phi_xx) / len; // this is curvature = dphi/ds

                    o.z_xy = -(py.noden_unscaled[0] - p.noden_unscaled[0]) / (py.x[1] - p.x[1]);
                    let tvec = [py.x[0] - p.x[0], py.x[1] - p.x[1], py.x[2] - p.x[2]];
                    let len = (tvec[1] * tvec[1] + tvec[2] * tvec[2]).sqrt();
                    o.kappa_xy = (py.phi_xx - p.phi_xx) / len;

                    o.z_yy = -(py.noden_unscaled[1] - p.noden_unscaled[1]) / (py.x[1] - p.x[1]);
                    o.kappa_yy = (py.phi_yy - p.phi_yy) / len;

                    // introduce Len factor per Eq. 4.4.18 in Cerveny's book
                    let len = norm2(&p.noden_unscaled);
                    o.z_xx /= len;
                    o.z_xy /= len;
                    o.z_yy /= len;
                    self.pts[idx(ix, iy)] = o;
                }
            }
        }
    }
}

/// The active rectangle / triangle of a boundary under a ray (the module variables
/// `IsegTopx`, `xTopSeg`, `Topx`, `Topn`, ... of the original).
#[derive(Debug, Clone, Copy)]
pub struct SegState {
    pub ix: usize,
    pub iy: usize,
    /// `false` once the ray has left the region where the boundary is defined.
    pub ok_x: bool,
    pub ok_y: bool,
    pub xseg: [f64; 2],
    pub yseg: [f64; 2],
    /// Corner of the active rectangle and normal of the active triangle.
    pub x: [f64; 3],
    pub n: [f64; 3],
    pub deltax: f64,
    pub deltay: f64,
}

impl SegState {
    /// Dummy segment info that forces a search for the active segment on the first call.
    pub fn new(b: &Bdry3D) -> SegState {
        SegState {
            ix: 0,
            iy: 0,
            ok_x: true,
            ok_y: true,
            xseg: [BIG, -BIG],
            yseg: [BIG, -BIG],
            x: [0.0; 3],
            n: [0.0; 3],
            deltax: if b.nx == 2 && b.gx[0] == -BIG { 2.0 * BIG } else { 0.0 },
            deltay: if b.ny == 2 && b.gy[0] == -BIG { 2.0 * BIG } else { 0.0 },
        }
    }

    #[inline(always)]
    pub fn ok(&self) -> bool {
        self.ok_x && self.ok_y
    }

    /// `GetTopSeg3D` / `GetBotSeg3D`: finds the rectangle and triangle under `x`.
    #[inline]
    pub fn update(&mut self, b: &Bdry3D, x: [f64; 3]) {
        if x[0] < self.xseg[0] || x[0] > self.xseg[1] {
            // MAXLOC( x_nodes, mask = x_nodes < x ): number of nodes below x
            let cnt = b.gx.partition_point(|&e| e < x[0]);
            if cnt > 0 && cnt < b.nx {
                self.ok_x = true;
                self.ix = cnt - 1;
                self.xseg = [b.gx[self.ix], b.gx[self.ix + 1]];
                self.deltax = self.xseg[1] - self.xseg[0];
            } else {
                self.ok_x = false;
            }
        }
        if x[1] < self.yseg[0] || x[1] > self.yseg[1] {
            let cnt = b.gy.partition_point(|&e| e < x[1]);
            if cnt > 0 && cnt < b.ny {
                self.ok_y = true;
                self.iy = cnt - 1;
                self.yseg = [b.gy[self.iy], b.gy[self.iy + 1]];
                self.deltay = self.yseg[1] - self.yseg[0];
            } else {
                self.ok_y = false;
            }
        }
        if self.ok_x && self.ok_y {
            let p = b.at(self.ix, self.iy);
            self.x = p.x;
            // identify the normal based on the active triangle of a pair
            // ( the triangle side normal points up and to the left )
            if (x[0] - p.x[0]) * -self.deltay + (x[1] - p.x[1]) * self.deltax < 0.0 {
                self.n = p.n1;
            } else {
                self.n = p.n2;
            }
            // a bad depth (a NaN) marks a region where the boundary is undefined
            if self.x[2].is_nan() || self.n.iter().any(|v| v.is_nan()) {
                self.ok_x = false;
                self.ok_y = false;
            }
        }
    }
}
