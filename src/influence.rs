//! Beam influence (`Influence`): the contribution of a single traced beam to the receivers.
//!
//! Every routine is generic over a [`Sink`], which decides what a contribution turns into:
//! complex pressure, intensity, arrivals or eigenrays.

use crate::math::{cdiv, cexp, csqrt, dot2, norm2, rdiv, spacing, C64, CI, PI, RAD_DEG};
use crate::ray::{Model2D, Ray2DPt};
use crate::ssp::SspSeg;

/// What `ApplyContribution` receives for one beam / receiver pair of the geometric beams.
#[derive(Debug, Clone, Copy)]
pub struct Contribution {
    /// 0-based receiver depth and range indices.
    pub iz: usize,
    pub ir: usize,
    /// Number of ray points up to the contributing segment (1-based index `is`).
    pub is: usize,
    pub amp: f64,
    pub phase_int: f64,
    pub delay: C64,
    pub cnst: f64,
    pub w: f64,
    pub rcvr_decl_angle: f64,
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
}

/// Receives beam contributions.
pub trait Sink {
    /// Geometric beams (`ApplyContribution`).
    fn apply(&mut self, c: &Contribution);
    /// Paraxial (Cerveny) and simple Gaussian beams add straight into the field.
    fn add(&mut self, iz: usize, ir: usize, v: C64);
    /// Eigenray trace for the simple Gaussian beams.
    fn eigen_hit(&mut self, _is: usize) {}
    /// `true` when the sink writes eigenrays (run type `E`).
    fn is_eigen(&self) -> bool {
        false
    }
}

/// Accumulates the pressure field (coherent, incoherent or semi-coherent TL).
pub struct FieldSink<'a> {
    /// `u[ iz + nz * ir ]`
    pub u: &'a mut [C64],
    pub nz: usize,
    pub omega: f64,
    pub coherent: bool,
    /// Extra `sqrt( 2 pi )` of the Gaussian beams in the incoherent sum.
    pub gaussian: bool,
}

impl Sink for FieldSink<'_> {
    #[inline(always)]
    fn apply(&mut self, c: &Contribution) {
        let u = &mut self.u[c.iz + self.nz * c.ir];
        if self.coherent {
            // Amp * EXP( -i ( omega * delay - phaseInt ) )
            let arg = self.omega * c.delay.re - c.phase_int;
            let mag = if c.delay.im == 0.0 { c.amp } else { c.amp * (self.omega * c.delay.im).exp() };
            let (s, co) = arg.sin_cos();
            u.re += mag * co;
            u.im -= mag * s;
        } else {
            let e = c.cnst * (self.omega * c.delay.im).exp();
            let mut v = e * e * c.w;
            if self.gaussian {
                v *= (2.0 * PI).sqrt();
            }
            u.re += v;
        }
    }

    #[inline(always)]
    fn add(&mut self, iz: usize, ir: usize, v: C64) {
        self.u[iz + self.nz * ir] += v;
    }
}

/// A single arrival contribution, replayed later in beam order by `AddArr`.
#[derive(Debug, Clone, Copy)]
pub struct ArrContribution {
    pub iz: u32,
    pub ir: u32,
    pub amp: f64,
    pub phase: f64,
    pub delay: C64,
    pub rcvr_decl_angle: f64,
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
}

/// Collects the arrival contributions of one beam.
#[derive(Default)]
pub struct ArrSink {
    pub list: Vec<ArrContribution>,
}

impl Sink for ArrSink {
    #[inline]
    fn apply(&mut self, c: &Contribution) {
        self.list.push(ArrContribution {
            iz: c.iz as u32,
            ir: c.ir as u32,
            amp: c.amp,
            phase: c.phase_int,
            delay: c.delay,
            rcvr_decl_angle: c.rcvr_decl_angle,
            num_top_bnc: c.num_top_bnc,
            num_bot_bnc: c.num_bot_bnc,
        });
    }
    fn add(&mut self, _iz: usize, _ir: usize, _v: C64) {}
}

/// Records which leading parts of the ray reach a receiver (eigenrays).
#[derive(Default)]
pub struct EigenSink {
    /// Number of ray points to write for each hit.
    pub hits: Vec<usize>,
}

impl Sink for EigenSink {
    #[inline]
    fn apply(&mut self, c: &Contribution) {
        self.hits.push(c.is);
    }
    fn add(&mut self, _iz: usize, _ir: usize, _v: C64) {}
    fn eigen_hit(&mut self, is: usize) {
        self.hits.push(is);
    }
    fn is_eigen(&self) -> bool {
        true
    }
}

/// `Hermite`: smoothing function, 1 on `[0, x1]`, cubic taper to 0 on `[x1, x2]`.
#[inline]
pub fn hermite(x: f64, x1: f64, x2: f64) -> f64 {
    let ax = x.abs();
    if ax <= x1 {
        1.0
    } else if ax >= x2 {
        0.0
    } else {
        let u = (ax - x1) / (x2 - x1);
        (1.0 + 2.0 * u) * (1.0 - u) * (1.0 - u)
    }
}

/// `BranchCut`: checks for a branch cut crossing and updates the KMAH index accordingly.
#[inline]
pub fn branch_cut(q1c: C64, q2c: C64, beam_kind: &[u8; 4], kmah: &mut i32) {
    if beam_kind[1] == b'W' {
        let (q1, q2) = (q1c.re, q2c.re);
        if (q1 < 0.0 && q2 >= 0.0) || (q1 > 0.0 && q2 <= 0.0) {
            *kmah = -*kmah;
        }
    } else if q2c.re < 0.0 {
        let (q1, q2) = (q1c.im, q2c.im);
        if (q1 < 0.0 && q2 >= 0.0) || (q1 > 0.0 && q2 <= 0.0) {
            *kmah = -*kmah;
        }
    }
}

/// `PickEpsilon`: the beam constant for the paraxial beams.
pub fn pick_epsilon(beam_kind: &[u8; 4], omega: f64, c: f64, gradc: [f64; 2], alpha: f64, dalpha: f64, r_loop: f64, eps_multiplier: f64) -> crate::error::Result<C64> {
    let mut eps_opt = C64::new(0.0, 0.0);
    match beam_kind[0] {
        b'C' | b'R' => match beam_kind[1] {
            b'F' => {
                let half_width = 2.0 / ((omega / c) * dalpha);
                eps_opt = CI * 0.5 * omega * half_width * half_width;
            }
            b'M' => {
                let half_width = (2.0 * c * 1000.0 * r_loop / omega).sqrt();
                eps_opt = CI * 0.5 * omega * half_width * half_width;
            }
            b'W' => {
                let cz = gradc[1];
                eps_opt = if cz == 0.0 {
                    C64::new(1.0e10, 0.0)
                } else {
                    C64::new((-alpha.sin() / (alpha.cos() * alpha.cos())) * c * c / cz, 0.0)
                };
            }
            _ => {}
        },
        b'G' | b'g' | b'^' | b'B' | b'S' => {
            let half_width = 2.0 / ((omega / c) * dalpha);
            eps_opt = CI * 0.5 * omega * half_width * half_width;
        }
        b'b' => {
            return Err(crate::error::BhError::fatal(
                "BELLHOP",
                "Geo Gaussian beams in ray-centered coords. not implemented in BELLHOP",
            ))
        }
        _ => {
            return Err(crate::error::BhError::fatal("PickEpsilon", "Unknown beam type (second letter of run type)"));
        }
    }
    Ok(eps_multiplier * eps_opt)
}

#[inline(always)]
fn caustic(q: f64, q_old: f64) -> bool {
    (q <= 0.0 && q_old > 0.0) || (q >= 0.0 && q_old < 0.0)
}

/// Index of receiver (`FLOOR( ( r - Rr( 1 ) ) / Delta_r ) + 1` clamped to `[lo, NRr]`).
#[inline(always)]
fn rcvr_index(r: f64, rr0: f64, delta_r: f64, nrr: usize, lo: i64) -> i64 {
    let v = ((r - rr0) / delta_r).floor();
    // the Fortran conversion of a huge value to INTEGER is undefined; saturate instead
    let i = if v >= 2.0e9 { 2_000_000_000 } else if v <= -2.0e9 { -2_000_000_000 } else { v as i64 + 1 };
    i.min(nrr as i64).max(lo)
}

/// The part of a ray segment's data that the geometric Cartesian beams need to evaluate
/// the receivers of one range column.
#[derive(Debug, Clone, Copy)]
pub struct GeoSeg {
    /// Number of ray points up to and including the end of this segment (1-based `is`).
    pub is: usize,
    pub x_ray: [f64; 2],
    pub rayt: [f64; 2],
    pub rayn: [f64; 2],
    pub rlen: f64,
    /// `q` at the start of the segment and its change over the segment.
    pub q_prev: f64,
    pub dqds: f64,
    pub q_old: f64,
    pub tau_prev: C64,
    pub dtau: C64,
    /// `Ratio1 * Amp( is )` and `c( is )`.
    pub amp: f64,
    pub c: f64,
    /// `Phase( is - 1 )` plus the caustic phase accumulated so far.
    pub phase: f64,
    pub zmin: f64,
    pub zmax: f64,
    pub q0: f64,
    /// Gaussian beams: floor on the beam width, `MIN( 0.01 * tau * c, lambda )`.
    pub sigma_floor: f64,
    pub rcvr_decl_angle: f64,
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
}

/// Walks the ray and reports every ( segment, receiver range ) pair for which the segment
/// brackets the receiver range. This is the range-marching logic shared by
/// `InfluenceGeoHatCart` and `InfluenceGeoGaussianCart`.
pub fn geo_cart_crossings<F: FnMut(&GeoSeg, usize)>(m: &Model2D, ray: &[Ray2DPt], alpha: f64, gaussian: bool, mut f: F) {
    const BEAM_WINDOW: f64 = 4.0;
    let nsteps = ray.len();
    if nsteps < 2 {
        return;
    }
    let rr = m.rr;
    let nrr = rr.len();
    let q0 = ray[0].c / m.dalpha; // Reference for J = q0 / q
    let mut phase = 0.0;
    let mut q_old = ray[0].q[0]; // used to track KMAH index
    let mut ra = ray[0].x[0]; // range at start of ray

    // index of the starting receiver range (1-based, as in the original)
    let mut ir = rr.partition_point(|&r| r < ra); // number of receivers strictly left of rA
    if ray[0].t[0] >= 0.0 {
        ir += 1; // right-going: first receiver at or right of rA
    }
    ir = ir.min(nrr).max(1);

    let point = m.run_type[3] == b'R';
    let ratio1 = if gaussian {
        if point {
            alpha.cos().abs().sqrt() / (2.0 * PI).sqrt()
        } else {
            1.0 / (2.0 * PI).sqrt()
        }
    } else if point {
        alpha.cos().abs().sqrt()
    } else {
        1.0
    };
    let arrivals = m.run_type[0] == b'A' || m.run_type[0] == b'a';

    for is in 1..nsteps {
        let (r0, r1) = (&ray[is - 1], &ray[is]);
        let rb = r1.x[0];
        let x_ray = r0.x;

        // compute normalized tangent (compute it because we need to measure the step length)
        let d = [r1.x[0] - r0.x[0], r1.x[1] - r0.x[1]];
        let dup_tol = 1.0e3 * spacing(r1.x[0]);
        // ( the length is only needed when a receiver range is crossed, or to detect a duplicate point )
        if d[0].abs() < dup_tol && d[1].abs() < dup_tol && norm2(&d) < dup_tol {
            continue; // if duplicate point in ray, skip to next step along the ray
        }

        let q = r0.q[0];
        if caustic(q, q_old) {
            phase += PI / 2.0; // phase shifts at caustics
        }
        q_old = q;

        // compute beam influence for this segment of the ray
        let (rmin, rmax) = (ra.min(rb), ra.max(rb));
        let mut seg: Option<GeoSeg> = None;
        loop {
            let r = rr[ir - 1];
            // is Rr( ir ) contained in [ rA, rB )? Then compute beam influence
            if r >= rmin && r < rmax {
                let seg = seg.get_or_insert_with(|| {
                    let rlen = norm2(&d);
                    let rayt = [d[0] / rlen, d[1] / rlen]; // unit tangent to ray
                    let rayn = [-rayt[1], rayt[0]]; // unit normal to ray
                    let rcvr_decl_angle = if arrivals { RAD_DEG * rayt[1].atan2(rayt[0]) } else { 0.0 };

                    let (radius_max, sigma_floor);
                    if gaussian {
                        // calculate beam width
                        let lambda = r0.c / m.freq;
                        sigma_floor = ((0.01_f32 as f64) * r1.tau.re * r1.c).min(lambda);
                        let mut sigma = r0.q[0].abs().max(r1.q[0].abs()) / q0; // beam radius (normal to ray)
                        sigma = sigma.max(sigma_floor); // min lambda, unless near
                        sigma /= rayt[0].abs(); // projected onto vertical line
                        radius_max = BEAM_WINDOW * sigma;
                    } else {
                        sigma_floor = 0.0;
                        // beam radius projected onto vertical line
                        radius_max = r0.q[0].abs().max(r1.q[0].abs()) / q0 / rayt[0].abs();
                    }

                    // depth limits of beam
                    let (zmin, zmax) = if rayt[0].abs() > 0.5 {
                        (r0.x[1].min(r1.x[1]) - radius_max, r0.x[1].max(r1.x[1]) + radius_max) // shallow angle ray
                    } else {
                        (-f64::MAX, f64::MAX) // steep angle ray
                    };

                    GeoSeg {
                        is: is + 1,
                        x_ray,
                        rayt,
                        rayn,
                        rlen,
                        q_prev: r0.q[0],
                        dqds: r1.q[0] - r0.q[0],
                        q_old,
                        tau_prev: r0.tau,
                        dtau: r1.tau - r0.tau,
                        amp: ratio1 * r1.amp,
                        c: r1.c,
                        phase: r0.phase + phase,
                        zmin,
                        zmax,
                        q0,
                        sigma_floor,
                        rcvr_decl_angle,
                        num_top_bnc: r1.num_top_bnc,
                        num_bot_bnc: r1.num_bot_bnc,
                    }
                });
                f(seg, ir - 1);
            }

            // bump receiver index, ir, towards rB
            let ir_tt;
            if r < rb {
                if ir >= nrr {
                    break; // go to next step on ray
                }
                ir_tt = ir + 1; // bump right
                if rr[ir_tt - 1] >= rb {
                    break;
                }
            } else {
                if ir <= 1 {
                    break; // go to next step on ray
                }
                ir_tt = ir - 1; // bump left
                if rr[ir_tt - 1] <= rb {
                    break;
                }
            }
            ir = ir_tt;
        }

        ra = rb;
    }
}

/// Evaluates the receivers of range column `ir` for one segment of a geometric beam
/// (the body of the `RcvrDepths` loop).
#[inline(always)]
pub fn geo_cart_column<S: Sink>(m: &Model2D, seg: &GeoSeg, ir: usize, gaussian: bool, sink: &mut S) {
    const BEAM_WINDOW: f64 = 4.0;
    let r = m.rr[ir];
    let dr = r - seg.x_ray[0];
    let (iz_lo, iz_hi) = if m.run_type[4] == b'I' {
        // irregular grid: one receiver per range, at depth Rz( ir )
        let z = m.rz[ir];
        if z < seg.zmin || z > seg.zmax {
            return;
        }
        (ir, ir + 1)
    } else {
        // receiver depths are sorted, so the window [ zmin, zmax ] is a contiguous index range
        (m.rz.partition_point(|&z| z < seg.zmin), m.rz.partition_point(|&z| z <= seg.zmax))
    };
    let irregular = m.run_type[4] == b'I';

    for izz in iz_lo..iz_hi {
        let z = m.rz[izz];
        let dz = z - seg.x_ray[1];
        // note s can be outside [0, 1] when beam is extrapolated outside the ray segment
        let s = (dr * seg.rayt[0] + dz * seg.rayt[1]) / seg.rlen; // proportional distance along ray
        let n = (dr * seg.rayn[0] + dz * seg.rayn[1]).abs(); // normal distance to ray
        let q = seg.q_prev + s * seg.dqds; // interpolated amplitude

        let (cnst, w);
        if gaussian {
            let mut sigma = (q / seg.q0).abs(); // beam radius
            let sigma1 = sigma.max(seg.sigma_floor); // min lambda, unless near
            if n >= BEAM_WINDOW * sigma1 {
                continue;
            }
            // The floor on sigma avoids Inf * 0 exactly on a caustic (q = 0).
            sigma = sigma.max(1.0e-10 * sigma1);
            cnst = (seg.c / (seg.q0 * sigma)).sqrt() * seg.amp;
            w = (sigma / sigma1) * (-0.5 * (n / sigma1) * (n / sigma1)).exp(); // Gaussian decay
        } else {
            let radius_max = (q / seg.q0).abs(); // beam radius
            if n >= radius_max {
                continue;
            }
            cnst = (seg.c / q.abs()).sqrt() * seg.amp;
            w = (radius_max - n) / radius_max; // hat function: 1 on center, 0 on edge
        }
        // travel time (real part) extrapolated, absorption (imaginary part) only interpolated within the segment
        let delay = C64::new(seg.tau_prev.re + s * seg.dtau.re, seg.tau_prev.im + s.max(0.0).min(1.0) * seg.dtau.im);
        let mut phase_int = seg.phase;
        if caustic(q, seg.q_old) {
            phase_int += PI / 2.0; // phase shifts at caustics
        }
        sink.apply(&Contribution {
            iz: if irregular { 0 } else { izz },
            ir,
            is: seg.is,
            amp: cnst * w,
            phase_int,
            delay,
            cnst,
            w,
            rcvr_decl_angle: seg.rcvr_decl_angle,
            num_top_bnc: seg.num_top_bnc,
            num_bot_bnc: seg.num_bot_bnc,
        });
    }
}

/// `InfluenceGeoHatCart` / `InfluenceGeoGaussianCart`: geometric hat-shaped or Gaussian
/// beams in Cartesian coordinates.
pub fn influence_geo_cart<S: Sink>(m: &Model2D, ray: &[Ray2DPt], alpha: f64, gaussian: bool, sink: &mut S) {
    geo_cart_crossings(m, ray, alpha, gaussian, |seg, ir| geo_cart_column(m, seg, ir, gaussian, sink));
}

/// Indices of the sorted depths `rz` that lie in `[ zlo, zhi ]`, padded a little so that
/// round-off can never exclude a receiver the exact test would accept.
#[inline(always)]
fn depth_window(rz: &[f64], zlo: f64, zhi: f64) -> (usize, usize) {
    let pad = 1.0e-9 * (zhi - zlo).abs() + 1.0e-9 * zlo.abs().max(zhi.abs()) + 1.0e-12;
    (rz.partition_point(|&z| z < zlo - pad), rz.partition_point(|&z| z <= zhi + pad))
}

/// `InfluenceGeoHatRayCen`: geometrically-spreading hat-shaped beams in ray-centered coordinates.
///
/// The original loops over every receiver depth and, inside, over every step of the ray.
/// Here the loops are interchanged and, for each ray step, only the depths that the beam can
/// reach are visited; each receiver still gets exactly the same contributions in the same
/// order. (Eigenray runs keep the original nesting so that rays are reported in the same order.)
pub fn influence_geo_hat_raycen<S: Sink>(m: &Model2D, ray: &[Ray2DPt], alpha: f64, sink: &mut S) {
    let nsteps = ray.len();
    if nsteps < 2 {
        return;
    }
    let rr = m.rr;
    let nrr = rr.len();
    let delta_r = m.delta_r;

    // phase shifts at caustics (rotations of q)
    let mut kmah_phase = vec![0.0; nsteps];
    for is in 1..nsteps {
        kmah_phase[is] = kmah_phase[is - 1];
        if caustic(ray[is].q[0], ray[is - 1].q[0]) {
            kmah_phase[is] = kmah_phase[is - 1] + PI / 2.0;
        }
    }

    let q0 = ray[0].c / m.dalpha; // Reference for J = q0 / q

    // pre-calculate ray normal based on tangent with c(s) scaling
    let znv: Vec<f64> = ray.iter().map(|p| -p.t[0] * p.c).collect();
    let rnv: Vec<f64> = ray.iter().map(|p| p.t[1] * p.c).collect();

    let ratio1 = if m.run_type[3] == b'R' { alpha.cos().abs().sqrt() } else { 1.0 };
    // pre-apply some scaling
    let amp: Vec<f64> = ray.iter().map(|p| ratio1 * p.c.sqrt() * p.amp).collect();

    let index = |r: f64| -> i64 {
        if delta_r == 0.0 {
            // case of just a single receiver
            if r > rr[0] {
                1
            } else {
                0
            }
        } else {
            rcvr_index(r, rr[0], delta_r, nrr, 0)
        }
    };

    // state at the start of the ray for receiver depth zr
    let start_state = |zr: f64| -> (f64, f64, i64) {
        if znv[0].abs() < 1.0e-6 {
            (1.0e10, 1.0e10, 1) // normal parallel to horizontal receiver line
        } else {
            let na = (zr - ray[0].x[1]) / znv[0];
            let ra = ray[0].x[0] + na * rnv[0];
            (na, ra, index(ra))
        }
    };

    // contributions of the ray segment ending at step `is` to the receivers between irA and irB
    let segment = |sink: &mut S, iz: usize, is: usize, na: f64, ra: f64, ira: i64, nb: f64, rb: f64, irb: i64| {
        let q_old = ray[is - 1].q[0]; // used to track KMAH index
        let rcvr_decl_angle = RAD_DEG * ray[is].t[1].atan2(ray[is].t[0]);
        let dq = ray[is].q[0] - ray[is - 1].q[0];
        let dtau = ray[is].tau - ray[is - 1].tau;

        let (start, end, step) = if irb > ira { (ira + 1, irb, 1) } else { (ira, irb + 1, -1) };
        let mut ir = start;
        loop {
            if (step > 0 && ir > end) || (step < 0 && ir < end) {
                break;
            }
            let iru = (ir - 1) as usize;
            let wt = (rr[iru] - ra) / (rb - ra);
            let n = (na + wt * (nb - na)).abs();
            let q = ray[is - 1].q[0] + wt * dq; // interpolated amplitude
            let l = q.abs() / q0; // beam radius

            if n < l {
                // in beamwindow?
                let delay = ray[is - 1].tau + wt * dtau; // interpolated delay
                let cnst = amp[is] / q.abs().sqrt();
                let w = (l - n) / l; // hat function: 1 on center, 0 on edge
                let mut phase_int = ray[is - 1].phase + kmah_phase[is - 1];
                if caustic(q, q_old) {
                    phase_int += PI / 2.0; // phase shift at caustics
                }
                sink.apply(&Contribution {
                    iz,
                    ir: iru,
                    is: is + 1,
                    amp: cnst * w,
                    phase_int,
                    delay,
                    cnst,
                    w,
                    rcvr_decl_angle,
                    num_top_bnc: ray[is].num_top_bnc,
                    num_bot_bnc: ray[is].num_bot_bnc,
                });
            }
            ir += step;
        }
    };

    let rz = &m.rz[..m.nrz_per_range];

    if sink.is_eigen() {
        // original nesting: receiver depths outside, ray steps inside
        for (iz, &zr) in rz.iter().enumerate() {
            let (mut na, mut ra, mut ira) = start_state(zr);
            for is in 1..nsteps {
                if znv[is].abs() < 1.0e-10 {
                    continue; // If normal parallel to TL-line, skip to next step on ray
                }
                let nb = (zr - ray[is].x[1]) / znv[is];
                let rb = ray[is].x[0] + nb * rnv[is];
                let irb = index(rb);
                // detect and skip duplicate points (happens at boundary reflection)
                if !((ray[is].x[0] - ray[is - 1].x[0]).abs() < 1.0e3 * spacing(ray[is].x[0]) || ira == irb) {
                    segment(sink, iz, is, na, ra, ira, nb, rb, irb);
                }
                ra = rb;
                na = nb;
                ira = irb;
            }
        }
        return;
    }

    let mut prev = 0usize; // the step that holds the "A" end of the current segment
    for is in 1..nsteps {
        if znv[is].abs() < 1.0e-10 {
            continue; // If normal parallel to TL-line, skip to next step on ray
        }
        // duplicate points (happens at boundary reflection) contribute nothing
        if (ray[is].x[0] - ray[is - 1].x[0]).abs() >= 1.0e3 * spacing(ray[is].x[0]) {
            // A receiver can only be inside the beam ( |n| < |q| / q0 ) if the normal distance at
            // one end of the segment is below the largest beam radius, or changes sign in between.
            let lmax = ray[is - 1].q[0].abs().max(ray[is].q[0].abs()) / q0;
            let special = prev == 0 && znv[0].abs() < 1.0e-6;
            let (lo, hi) = if special || znv[prev] * znv[is] < 0.0 || !lmax.is_finite() {
                (0, rz.len())
            } else {
                let (zp, zb) = (ray[prev].x[1], ray[is].x[1]);
                let (ap, ab) = (lmax * znv[prev].abs(), lmax * znv[is].abs());
                depth_window(rz, (zp - ap).min(zb - ab), (zp + ap).max(zb + ab))
            };
            for iz in lo..hi {
                let zr = rz[iz];
                let (na, ra, ira) = if prev == 0 {
                    start_state(zr)
                } else {
                    let na = (zr - ray[prev].x[1]) / znv[prev];
                    let ra = ray[prev].x[0] + na * rnv[prev];
                    (na, ra, index(ra))
                };
                let nb = (zr - ray[is].x[1]) / znv[is];
                let rb = ray[is].x[0] + nb * rnv[is];
                let irb = index(rb);
                if ira != irb {
                    segment(sink, iz, is, na, ra, ira, nb, rb, irb);
                }
            }
        }
        prev = is;
    }
}

/// `InfluenceSGB`: Bucker's Simple Gaussian Beams in Cartesian coordinates.
pub fn influence_sgb<S: Sink>(m: &Model2D, ray: &[Ray2DPt], alpha: f64, sink: &mut S) {
    let nsteps = ray.len();
    let rr = m.rr;
    let nrr = rr.len();
    let omega = m.omega;
    let dalpha = m.dalpha;

    let ratio1 = alpha.cos().abs().sqrt();
    let mut phase = 0.0;
    let mut q_old = 1.0;
    let beta = 0.98_f32 as f64; // Beam Factor
    let a = -4.0 * beta.ln() / (dalpha * dalpha);
    let cn = dalpha * (a / PI).sqrt();
    let mut ra = ray[0].x[0];
    let mut ir = 0usize;

    for is in 1..nsteps {
        let rb = ray[is].x[0];

        // phase shifts at caustics
        let mut q = ray[is - 1].q[0];
        if (q < 0.0 && q_old >= 0.0) || (q > 0.0 && q_old <= 0.0) {
            phase += PI / 2.0;
        }
        q_old = q;

        // Loop over bracketed receiver ranges
        while (rb - ra).abs() > 1.0e3 * spacing(ra) && rb > rr[ir] {
            let w = (rr[ir] - ra) / (rb - ra);
            let x = [ray[is - 1].x[0] + w * (ray[is].x[0] - ray[is - 1].x[0]), ray[is - 1].x[1] + w * (ray[is].x[1] - ray[is - 1].x[1])];
            let rayt1 = ray[is - 1].t[1] + w * (ray[is].t[1] - ray[is - 1].t[1]);
            q = ray[is - 1].q[0] + w * (ray[is].q[0] - ray[is - 1].q[0]);
            let tau = ray[is - 1].tau + w * (ray[is].tau - ray[is - 1].tau);

            // following is incorrect because ray doesn't always use a step of deltas
            let sint = is as f64 * m.deltas + w * m.deltas;

            if (q < 0.0 && q_old >= 0.0) || (q > 0.0 && q_old <= 0.0) {
                phase += PI / 2.0; // phase shifts at caustics
            }

            for iz in 0..m.nrz_per_range {
                let deltaz = m.rz[iz] - x[1]; // ray to rcvr distance
                if sink.is_eigen() {
                    sink.eigen_hit(is + 1);
                } else {
                    let cpa = (deltaz * (rb - ra)).abs()
                        / ((rb - ra) * (rb - ra) + (ray[is].x[1] - ray[is - 1].x[1]).powi(2)).sqrt();
                    let ds = (deltaz * deltaz - cpa * cpa).sqrt();
                    let sx1 = sint + ds;
                    let thet = (cpa / sx1).atan();
                    let delay = tau + rayt1 * deltaz;
                    let contri = ratio1 * cn * ray[is].amp
                        * cexp(C64::new(-a * thet * thet, 0.0) - CI * (omega * delay - ray[is].phase - phase))
                        / sx1.sqrt();
                    sink.add(iz, ir, contri);
                }
            }

            q_old = q;
            ir += 1;
            if ir >= nrr {
                return;
            }
        }
        ra = rb;
    }
}

/// `InfluenceCervenyRayCen`: paraxial (Cerveny-style) beams in ray-centered coordinates.
#[allow(clippy::too_many_arguments)]
pub fn influence_cerveny_raycen<S: Sink>(
    m: &Model2D,
    ray: &[Ray2DPt],
    eps: C64,
    alpha: f64,
    i_beam_window2: i32,
    radius_max: f64,
    sink: &mut S,
) {
    let nsteps = ray.len();
    let rr = m.rr;
    let nrr = rr.len();
    let omega = m.omega;
    let beam = &m.env.beam;
    let kind = &m.beam_kind;

    let eps_v: Vec<C64> =
        ray.iter().map(|p| if kind[1] == b'C' { CI * (p.q[0] / p.q[1]).abs() } else { eps }).collect();
    let pvb: Vec<C64> = ray.iter().zip(&eps_v).map(|(p, e)| p.p[0] + e * p.p[1]).collect();
    let qvb: Vec<C64> = ray.iter().zip(&eps_v).map(|(p, e)| p.q[0] + e * p.q[1]).collect();

    // pre-calculate ray normal based on tangent with c(s) scaling
    let znv: Vec<f64> = ray.iter().map(|p| -p.t[0] * p.c).collect();
    let rnv: Vec<f64> = ray.iter().map(|p| p.t[1] * p.c).collect();

    let ratio1 = if m.run_type[3] == b'R' { alpha.cos().abs().sqrt() } else { 1.0 };

    // compute KMAH index
    let mut kmahv = vec![1i32; nsteps];
    for is in 1..nsteps {
        kmahv[is] = kmahv[is - 1];
        branch_cut(qvb[is - 1], qvb[is], kind, &mut kmahv[is]);
    }

    let incoh = m.run_type[0] == b'I' || m.run_type[0] == b'S';
    let rz = &m.rz[..m.nrz_per_range];

    // The original loops over receiver depths, images and ray steps (in that order). Here the
    // ray steps are the outer loop and only the depths within reach of the beam are visited:
    // beyond 2 * RadiusMax from the central ray the Hermite taper makes the contribution an
    // exact zero. Every receiver still gets the same contributions in the same order.
    for image in 1..=beam.n_image {
        // depth of the (image of the) ray point at a step
        let zimg = |is: usize| -> f64 {
            match image {
                1 => ray[is].x[1],                       // True beam
                2 => 2.0 * m.top_depth - ray[is].x[1],   // Surface-reflected beam
                _ => 2.0 * m.bot_depth - ray[is].x[1],   // Bottom-reflected beam
            }
        };
        let rnt = |is: usize| -> f64 {
            if image == 1 {
                rnv[is]
            } else {
                -rnv[is]
            }
        };

        let mut prev: Option<usize> = None;
        for is in 1..nsteps {
            // Compute ray-centered coordinates, (znV, rnV)
            if znv[is].abs() < f64::EPSILON {
                continue; // If normal parallel to TL-line, skip to next step on ray
            }
            let Some(ip) = prev else {
                prev = Some(is); // the first usable step only sets the starting point
                continue;
            };
            prev = Some(is);
            // skip duplicate points (happens at boundary reflection)
            if (ray[is].x[0] - ray[is - 1].x[0]).abs() < 1.0e3 * spacing(ray[is].x[0]) {
                continue;
            }

            let reach = 2.0 * radius_max;
            let (lo, hi) = if znv[ip] * znv[is] < 0.0 || !reach.is_finite() {
                (0, rz.len())
            } else {
                let (zp, zb) = (zimg(ip), zimg(is));
                let (ap, ab) = (reach * znv[ip].abs(), reach * znv[is].abs());
                depth_window(rz, (zp - ap).min(zb - ab), (zp + ap).max(zb + ab))
            };

            for iz in lo..hi {
                let zr = rz[iz];
                let na = (zr - zimg(ip)) / znv[ip];
                let ra = ray[ip].x[0] + na * rnt(ip);
                let ir1 = rcvr_index(ra, rr[0], m.delta_r, nrr, 1);
                let nb = (zr - zimg(is)) / znv[is];
                let rb = ray[is].x[0] + nb * rnt(is);
                let ir2 = rcvr_index(rb, rr[0], m.delta_r, nrr, 1); // index of receiver
                if ir1 >= ir2 {
                    continue;
                }

                for ir in (ir1 + 1)..=ir2 {
                    let iru = (ir - 1) as usize;
                    let w = (rr[iru] - ra) / (rb - ra);
                    let p = pvb[is - 1] + w * (pvb[is] - pvb[is - 1]);
                    let q = qvb[is - 1] + w * (qvb[is] - qvb[is - 1]);
                    let gamma = cdiv(p, q);
                    let n = na + w * (nb - na);
                    let nsq = n * n;

                    if gamma.im > 0.0 {
                        continue; // Unbounded beam
                    }

                    if -0.5 * omega * gamma.im * nsq < i_beam_window2 as f64 {
                        // Within beam window?
                        let taper = hermite(n, radius_max, 2.0 * radius_max);
                        if taper == 0.0 {
                            continue;
                        }
                        let c = ray[is - 1].c;
                        let tau = ray[is - 1].tau + w * (ray[is].tau - ray[is - 1].tau);
                        let mut contri = ratio1 * ray[is].amp * csqrt(rdiv(c * eps_v[is].norm(), q))
                            * cexp(-CI * (omega * (tau + 0.5 * gamma * nsq) - ray[is].phase));

                        match beam.component {
                            b'V' => {
                                // vertical component (DOT_PRODUCT conjugates its first argument)
                                let p_n = -CI * omega * gamma * n * contri;
                                let p_s = -CI * omega / c * contri;
                                contri = c * (p_n.conj() * ray[is].t[0] + p_s.conj() * ray[is].t[1]);
                            }
                            b'H' => {
                                // horizontal component
                                let p_n = -CI * omega * gamma * n * contri;
                                let p_s = -CI * omega / c * contri;
                                contri = c * (-p_n * ray[is].t[1] + p_s * ray[is].t[0]);
                            }
                            _ => {}
                        }

                        let mut kmah = kmahv[is - 1];
                        branch_cut(qvb[is - 1], q, kind, &mut kmah); // Get correct branch of SQRT

                        if kmah < 0 {
                            contri = -contri;
                        }
                        if image == 2 {
                            contri = -contri;
                        }
                        if incoh {
                            contri = C64::new(contri.norm_sqr(), 0.0);
                        }
                        sink.add(iz, iru, taper * contri);
                    }
                }
            }
        }
    }
}

/// `InfluenceCervenyCart`: paraxial (Cerveny-style) beams in Cartesian coordinates.
#[allow(clippy::too_many_arguments)]
pub fn influence_cerveny_cart<S: Sink>(
    m: &Model2D,
    ray: &[Ray2DPt],
    eps: C64,
    alpha: f64,
    i_beam_window2: i32,
    radius_max: f64,
    seg: &mut SspSeg,
    sink: &mut S,
) {
    let nsteps = ray.len();
    let rr = m.rr;
    let nrr = rr.len();
    let omega = m.omega;
    let beam = &m.env.beam;
    let kind = &m.beam_kind;
    let zero = C64::new(0.0, 0.0);

    let eps_v: Vec<C64> =
        ray.iter().map(|p| if kind[1] == b'C' { CI * (p.q[0] / p.q[1]).abs() } else { eps }).collect();
    let pvb: Vec<C64> = ray.iter().zip(&eps_v).map(|(p, e)| p.p[0] + e * p.p[1]).collect();
    let qvb: Vec<C64> = ray.iter().zip(&eps_v).map(|(p, e)| p.q[0] + e * p.q[1]).collect();

    let ratio1 = if m.run_type[3] == b'R' { alpha.cos().abs().sqrt() } else { 1.0 };

    // Form gamma and KMAH index
    let mut gamma_v = vec![zero; nsteps];
    let mut kmahv = vec![1i32; nsteps];
    for is in 0..nsteps {
        let rayt = [ray[is].c * ray[is].t[0], ray[is].c * ray[is].t[1]]; // unit tangent
        let rayn = [rayt[1], -rayt[0]]; // unit normal

        let s = m.ssp.eval2(ray[is].x, seg);
        let csq = s.c * s.c;
        let cs = dot2(s.gradc, rayt);
        let cn = dot2(s.gradc, rayn);
        let (tr, tz) = (rayt[0], rayt[1]);

        if qvb[is] != zero {
            gamma_v[is] = 0.5 * (cdiv(pvb[is], qvb[is]) * tr * tr + 2.0 * cn / csq * tz * tr - cs / csq * tz * tz);
        }
        if is > 0 {
            kmahv[is] = kmahv[is - 1];
            branch_cut(qvb[is - 1], qvb[is], kind, &mut kmahv[is]);
        }
    }

    let coherent = m.run_type[0] == b'C';
    let incoh = m.run_type[0] == b'I' || m.run_type[0] == b'S';
    let rz = &m.rz[..m.nrz_per_range];

    for is in 2..nsteps {
        if ray[is].x[0] > rr[nrr - 1] {
            return;
        }
        let ra = ray[is - 1].x[0];
        let rb = ray[is].x[0];
        if (rb - ra).abs() < 1.0e3 * spacing(rb) {
            continue; // don't process duplicate points
        }

        // Compute upper index on rcvr line
        let ira = rcvr_index(ra, rr[0], m.delta_r, nrr, 0);
        let irb = rcvr_index(rb, rr[0], m.delta_r, nrr, 1);
        if ira >= irb {
            continue;
        }

        for ir in (ira + 1)..=irb {
            let iru = (ir - 1) as usize;
            let w = (rr[iru] - ra) / (rb - ra);

            let x = [ray[is - 1].x[0] + w * (ray[is].x[0] - ray[is - 1].x[0]), ray[is - 1].x[1] + w * (ray[is].x[1] - ray[is - 1].x[1])];
            let rayt1 = ray[is - 1].t[1] + w * (ray[is].t[1] - ray[is - 1].t[1]);
            let c = ray[is - 1].c + w * (ray[is].c - ray[is - 1].c);
            let q = qvb[is - 1] + w * (qvb[is] - qvb[is - 1]);
            let tau = ray[is - 1].tau + w * (ray[is].tau - ray[is - 1].tau);
            let gamma = gamma_v[is - 1] + w * (gamma_v[is] - gamma_v[is - 1]);

            if gamma.im > 0.0 {
                continue; // Unbounded beam
            }

            let mut cnst = ratio1 * csqrt(rdiv(c * eps_v[is - 1].norm(), q));

            // Get correct branch of SQRT
            let mut kmah = kmahv[is - 1];
            branch_cut(qvb[is - 1], q, kind, &mut kmah);
            if kmah < 0 {
                cnst = -cnst;
            }

            // Beyond 2 * RadiusMax from the (image) ray the Hermite taper is an exact zero, so
            // only the receiver depths within that reach of one of the images need visiting.
            let reach = 2.0 * radius_max;
            let mut wins = [(0usize, 0usize); 3];
            let nimg = beam.n_image.min(3);
            for (k, win) in wins.iter_mut().enumerate().take(nimg) {
                let zc = match k {
                    0 => x[1],
                    1 => 2.0 * m.top_depth - x[1],
                    _ => 2.0 * m.bot_depth - x[1],
                };
                *win = if reach.is_finite() { depth_window(rz, zc - reach, zc + reach) } else { (0, rz.len()) };
            }
            let lo_all = wins[..nimg].iter().map(|w| w.0).min().unwrap_or(0);
            let hi_all = wins[..nimg].iter().map(|w| w.1).max().unwrap_or(0);

            for iz in lo_all..hi_all {
                if !wins[..nimg].iter().any(|w| iz >= w.0 && iz < w.1) {
                    continue;
                }
                let zr = rz[iz];
                let mut contri = zero;
                for image in 1..=beam.n_image {
                    let (deltaz, polarity) = match image {
                        1 => (zr - x[1], 1.0),                             // True beam
                        2 => (-zr + 2.0 * m.top_depth - x[1], -1.0),        // Surface reflected beam
                        _ => (-zr + 2.0 * m.bot_depth - x[1], 1.0),         // Bottom reflected beam (assumes rigid bottom)
                    };
                    if -omega * gamma.im * deltaz * deltaz < i_beam_window2 as f64 {
                        let taper = hermite(deltaz, radius_max, 2.0 * radius_max);
                        if taper != 0.0 {
                            contri += polarity * ray[is].amp * taper
                                * cexp(-CI * (omega * (tau + rayt1 * deltaz + gamma * deltaz * deltaz) - ray[is].phase));
                        }
                    }
                }

                // contribution to field
                if coherent {
                    contri = cnst * contri;
                } else if incoh {
                    contri = C64::new((cnst * contri).norm_sqr(), 0.0);
                }
                sink.add(iz, iru, contri);
            }
        }
    }
}

/// `ScalePressure`: scale the accumulated field by the beam spacing and the spreading law.
pub fn scale_pressure(dalpha: f64, c: f64, r: &[f64], u: &mut [C64], nrz: usize, run_type: &[u8; 7], freq: f64) {
    // Compute scale factor for field
    let cnst = match run_type[1] {
        b'C' | b'R' => {
            if run_type[0] == b'C' {
                -dalpha * freq.sqrt() / c
            } else {
                -dalpha.sqrt() * freq.sqrt() / c
            }
        }
        _ => -1.0,
    };

    if run_type[0] != b'C' {
        // For incoherent run, convert intensity to pressure
        for v in u.iter_mut() {
            *v = C64::new(v.re.sqrt(), 0.0);
        }
    }

    // scale and/or incorporate cylindrical spreading
    for (ir, &rng) in r.iter().enumerate() {
        let factor = if run_type[3] == b'X' {
            -4.0 * PI.sqrt() * cnst // line source
        } else if rng == 0.0 {
            0.0 // avoid /0 at origin, return pressure = 0
        } else {
            cnst / rng.abs().sqrt() // point source
        };
        for v in u[nrz * ir..nrz * (ir + 1)].iter_mut() {
            *v *= factor;
        }
    }
}
