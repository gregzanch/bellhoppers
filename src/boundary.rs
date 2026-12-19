//! Altimetry (top) and bathymetry (bottom) for the 2D model (`bdryMod`).

use crate::error::{BhError, Result};
use crate::ldio::LdReader;
use crate::math::{big_range, maxloc_less, monotonic, norm2, C64};
use std::path::Path;

/// Geoacoustic properties attached to a boundary node (long-format files).
#[derive(Debug, Clone, Copy, Default)]
pub struct BdryHs {
    pub alpha_r: f64,
    pub alpha_i: f64,
    pub beta_r: f64,
    pub beta_i: f64,
    pub rho: f64,
    pub cp: C64,
    pub cs: C64,
}

/// One node of a piecewise-linear boundary, with the data of the segment that starts at it.
#[derive(Debug, Clone, Copy, Default)]
pub struct BdryPt {
    /// Coordinate ( r, z ) in metres.
    pub x: [f64; 2],
    /// Unit tangent and outward normal of the segment.
    pub t: [f64; 2],
    pub n: [f64; 2],
    /// Tangent and normal at the node (curvilinear option).
    pub nodet: [f64; 2],
    pub noden: [f64; 2],
    /// Segment length and curvature.
    pub len: f64,
    pub kappa: f64,
    pub dx: f64,
    pub dxx: f64,
    pub dss: f64,
    pub hs: BdryHs,
}

/// A top or bottom boundary.
#[derive(Debug, Clone)]
pub struct Boundary {
    pub pts: Vec<BdryPt>,
    /// Two-letter type: `L`/`C` (piecewise linear / curvilinear) and `S`/`L` (short / long format).
    pub kind: [u8; 2],
    pub is_top: bool,
    /// Ranges of the nodes, kept separately for fast segment searches.
    r: Vec<f64>,
}

impl Boundary {
    /// A flat boundary at the given depth.
    pub fn flat(depth: f64, is_top: bool) -> Boundary {
        let mut b = Boundary {
            pts: vec![
                BdryPt { x: [-big_range(), depth], ..Default::default() },
                BdryPt { x: [big_range(), depth], ..Default::default() },
            ],
            kind: *b"LS",
            is_top,
            r: Vec::new(),
        };
        b.compute_tangent_normal();
        b
    }

    /// Builds a boundary from user nodes ( range in metres, depth in metres ).
    /// `kind[0]` is `L` or `C`; geoacoustics may be given per node with `kind[1] == b'L'`.
    pub fn from_points(points: &[[f64; 2]], hs: Option<&[BdryHs]>, kind: [u8; 2], is_top: bool) -> Result<Boundary> {
        let which = if is_top { "ReadATI" } else { "ReadBTY" };
        if points.is_empty() {
            return Err(BhError::fatal(which, "boundary needs at least one point"));
        }
        let mut pts = Vec::with_capacity(points.len() + 2);
        pts.push(BdryPt::default());
        for (i, p) in points.iter().enumerate() {
            let mut bp = BdryPt { x: *p, ..Default::default() };
            if let Some(h) = hs {
                bp.hs = h[i];
            }
            pts.push(bp);
        }
        pts.push(BdryPt::default());
        let n = pts.len();
        pts[0].x = [-big_range(), points[0][1]];
        pts[n - 1].x = [big_range(), points[points.len() - 1][1]];
        let mut kind = kind;
        if kind[1] == b' ' || kind[1] == 0 {
            kind[1] = b'S';
        }
        let mut b = Boundary { pts, kind, is_top, r: Vec::new() };
        let r: Vec<f64> = b.pts.iter().map(|p| p.x[0]).collect();
        if !monotonic(&r) {
            return Err(BhError::fatal(
                which,
                if is_top { "Altimetry ranges are not monotonically increasing" } else { "Bathymetry ranges are not monotonically increasing" },
            ));
        }
        b.compute_tangent_normal();
        Ok(b)
    }

    /// Reads a `.ati` or `.bty` file. `depth_limit` is the top (bottom) depth of the SSP,
    /// which the altimetry (bathymetry) may not cross.
    pub fn from_file(path: &Path, is_top: bool, depth_limit: f64) -> Result<Boundary> {
        let which = if is_top { "ReadATI" } else { "ReadBTY" };
        let mut rd = LdReader::from_file(path).map_err(|_| {
            BhError::fatal(which, format!("Unable to open {} file {}", if is_top { "altimetry" } else { "bathymetry" }, path.display()))
        })?;
        let mut kind = [b' '; 2];
        rd.record().chars(&mut kind)?;
        match kind[0] {
            b'C' | b'L' => {}
            _ => {
                return Err(BhError::fatal(
                    which,
                    format!("Unknown option for selecting {} interpolation", if is_top { "altimetry" } else { "bathymetry" }),
                ))
            }
        }
        let mut npts = 0usize;
        rd.record().usize(&mut npts)?;
        match kind[1] {
            b'S' | b' ' | b'L' => {}
            _ => {
                return Err(BhError::fatal(
                    which,
                    format!("Unknown option for selecting {} interpolation", if is_top { "altimetry" } else { "bathymetry" }),
                ))
            }
        }
        let mut points = Vec::with_capacity(npts);
        let mut hs = Vec::with_capacity(npts);
        for _ in 0..npts {
            let mut x = [0.0; 2];
            let mut h = BdryHs::default();
            let mut rec = rd.record();
            rec.f64(&mut x[0])?;
            rec.f64(&mut x[1])?;
            if kind[1] == b'L' {
                rec.f64(&mut h.alpha_r)?;
                rec.f64(&mut h.beta_r)?;
                rec.f64(&mut h.rho)?;
                rec.f64(&mut h.alpha_i)?;
                rec.f64(&mut h.beta_i)?;
            }
            drop(rec);
            if is_top && x[1] < depth_limit {
                return Err(BhError::fatal("BELLHOP:ReadATI", "Altimetry rises above highest point in the sound speed profile"));
            }
            if !is_top && x[1] > depth_limit {
                return Err(BhError::fatal("BELLHOP:ReadBTY", "Bathymetry drops below lowest point in the sound speed profile"));
            }
            x[0] *= 1000.0; // km to m
            points.push(x);
            hs.push(h);
        }
        Boundary::from_points(&points, Some(&hs), kind, is_top)
    }

    pub fn npts(&self) -> usize {
        self.pts.len()
    }

    /// `ComputeBdryTangentNormal`: segment lengths, tangents, normals and curvatures; the
    /// boundary is extended with a constant depth to +/- infinity.
    pub fn compute_tangent_normal(&mut self) {
        let n = self.pts.len();
        let is_top = self.is_top;
        let b = &mut self.pts;

        b[0].x[0] = -big_range();
        b[0].x[1] = b[1].x[1];
        b[0].hs = b[1].hs;
        b[n - 1].x[0] = big_range();
        b[n - 1].x[1] = b[n - 2].x[1];
        b[n - 1].hs = b[n - 2].hs;

        for i in 0..n - 1 {
            let mut t = [b[i + 1].x[0] - b[i].x[0], b[i + 1].x[1] - b[i].x[1]];
            b[i].dx = t[1] / t[0];
            let len = norm2(&t);
            b[i].len = len;
            t = [t[0] / len, t[1] / len];
            b[i].t = t;
            b[i].n = if is_top { [t[1], -t[0]] } else { [-t[1], t[0]] };
        }

        if self.kind[0] == b'C' {
            // curvilinear option: tangent and normal at each node by averaging adjacent segments
            for i in 1..n - 1 {
                let sss = 0.5;
                b[i].nodet = [
                    (1.0 - sss) * b[i - 1].t[0] + sss * b[i].t[0],
                    (1.0 - sss) * b[i - 1].t[1] + sss * b[i].t[1],
                ];
            }
            b[0].nodet = [1.0, 0.0];
            b[n - 1].nodet = [1.0, 0.0];
            for p in b.iter_mut() {
                p.noden = if is_top { [p.nodet[1], -p.nodet[0]] } else { [-p.nodet[1], p.nodet[0]] };
            }
            // curvature in each segment
            for i in 0..n - 1 {
                b[i].dxx = (b[i + 1].dx - b[i].dx) / (b[i + 1].x[0] - b[i].x[0]);
                b[i].dss = b[i].dxx * b[i].t[0].powi(3);
                b[i].kappa = b[i].dss; // over-rides kappa = dphi/ds
            }
        } else {
            for p in b.iter_mut() {
                p.kappa = 0.0;
            }
        }
        self.r = self.pts.iter().map(|p| p.x[0]).collect();
    }

    /// `GetTopSeg` / `GetBotSeg`: 0-based index of the segment containing range `r`.
    #[inline]
    pub fn get_seg(&self, r: f64) -> Result<usize> {
        let i = maxloc_less(&self.r, r);
        if i > 0 && i < self.r.len() {
            Ok(i - 1)
        } else if self.is_top {
            Err(BhError::fatal("GetTopSeg", "Top altimetry undefined above the ray"))
        } else {
            Err(BhError::fatal("GetBotSeg", "Bottom bathymetry undefined below the source"))
        }
    }
}
