//! Beam influence in 3D (`Influence3D`): the contribution of a single traced beam to the
//! receivers, which sit on bearing lines (radials) through the source.

use super::ray3d::{ray_normal, ray_normal_unit, Model3D, Ray3DPt};
use crate::math::{dot2, norm2, spacing, C64, PI, RAD_DEG};

/// One beam / receiver contribution (`ApplyContribution`).
#[derive(Debug, Clone, Copy)]
pub struct Contribution3 {
    pub itheta: usize,
    pub iz: usize,
    pub ir: usize,
    /// 1-based index of the ray point at the end of the contributing segment.
    pub is: usize,
    pub amp: f64,
    pub phase_int: f64,
    pub delay: C64,
    pub cnst: f64,
    pub w: f64,
}

/// Receives beam contributions.
pub trait Sink3 {
    fn apply(&mut self, c: &Contribution3, ray: &[Ray3DPt]);
}

/// Accumulates the pressure field (coherent, incoherent or semi-coherent TL);
/// `p[ ( itheta * nz + iz ) * nr + ir ]`.
pub struct FieldSink3<'a> {
    pub p: &'a mut [C64],
    pub nz: usize,
    pub nr: usize,
    pub omega: f64,
    pub coherent: bool,
    /// Extra `2 pi` of the Gaussian beams in the incoherent sum.
    pub gaussian: bool,
}

impl Sink3 for FieldSink3<'_> {
    #[inline(always)]
    fn apply(&mut self, c: &Contribution3, _ray: &[Ray3DPt]) {
        let u = &mut self.p[(c.itheta * self.nz + c.iz) * self.nr + c.ir];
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
                v *= 2.0 * PI;
            }
            u.re += v;
        }
    }
}

/// A single arrival contribution, replayed later in beam order by `AddArr3D`.
#[derive(Debug, Clone, Copy)]
pub struct ArrContribution3 {
    pub idx: u32,
    pub amp: f64,
    pub phase: f64,
    pub delay: C64,
    pub rcvr_decl_angle: f64,
    pub rcvr_azim_angle: f64,
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
}

/// Collects the arrival contributions of one beam.
pub struct ArrSink3 {
    pub nz: usize,
    pub nr: usize,
    pub list: Vec<ArrContribution3>,
}

impl Sink3 for ArrSink3 {
    #[inline]
    fn apply(&mut self, c: &Contribution3, ray: &[Ray3DPt]) {
        let (a, b) = (&ray[c.is - 1], &ray[c.is - 2]);
        let rayt = [a.x[0] - b.x[0], a.x[1] - b.x[1], a.x[2] - b.x[2]]; // ray tangent
        self.list.push(ArrContribution3 {
            idx: ((c.itheta * self.nz + c.iz) * self.nr + c.ir) as u32,
            amp: c.amp,
            phase: c.phase_int,
            delay: c.delay,
            rcvr_decl_angle: RAD_DEG * rayt[2].atan2(norm2(&rayt[0..2])),
            rcvr_azim_angle: RAD_DEG * rayt[1].atan2(rayt[0]),
            num_top_bnc: a.num_top_bnc,
            num_bot_bnc: a.num_bot_bnc,
        });
    }
}

/// Records which leading parts of the ray reach a receiver (eigenrays).
#[derive(Default)]
pub struct EigenSink3 {
    pub hits: Vec<usize>,
}

impl Sink3 for EigenSink3 {
    #[inline]
    fn apply(&mut self, c: &Contribution3, _ray: &[Ray3DPt]) {
        self.hits.push(c.is);
    }
}

#[inline(always)]
fn caustic(q: f64, q_old: f64) -> bool {
    (q <= 0.0 && q_old > 0.0) || (q >= 0.0 && q_old < 0.0)
}

/// `ScaleBeam`: scaling for geometric beams; also fills in `DetQ` along the ray.
fn scale_beam(ray: &mut [Ray3DPt], ratio1: f64, alpha: f64, dalpha: f64, dbeta: f64) {
    let c1 = ray[0].c;
    let cosa = alpha.cos().abs();
    for r in ray.iter_mut() {
        r.amp = ratio1 * r.c * r.amp; // pre-apply some scaling
        r.det_q = r.q_tilde[0] * r.q_hat[1] - r.q_tilde[1] * r.q_hat[0];
        r.q_tilde = [dalpha * r.q_tilde[0] / c1, dalpha * r.q_tilde[1] / c1];
        r.q_hat = [cosa * dbeta * r.q_hat[0] / c1, cosa * dbeta * r.q_hat[1] / c1];
    }
}

const BEAM_WINDOW: f64 = 4.0; // kills beams outside e**(-0.5 * BeamWindow**2 )

/// `Influence3DGeoHatRayCen` and `Influence3DGeoGaussianRayCen`: geometrically-spreading
/// beams with a hat or Gaussian shape, in ray-centered coordinates.
pub fn influence3d_geo_raycen<S: Sink3>(m: &Model3D, xs: [f64; 3], ray: &mut [Ray3DPt], alpha: f64, gaussian: bool, sink: &mut S) {
    let nsteps = ray.len();
    if nsteps < 2 {
        return;
    }
    let mut ratio1 = alpha.cos().abs().sqrt() * (m.dalpha * m.dbeta).sqrt() / ray[0].c;
    if gaussian {
        ratio1 /= 2.0 * PI;
    }
    scale_beam(ray, ratio1, alpha, m.dalpha, m.dbeta); // scaling for geometric beams
    let ray: &[Ray3DPt] = ray;

    // phase shifts at caustics (rotations of Det_Q)
    let mut kmah = vec![0.0; nsteps];
    for is in 1..nsteps {
        kmah[is] = kmah[is - 1];
        if caustic(ray[is].det_q, ray[is - 1].det_q) {
            kmah[is] = kmah[is - 1] + PI / 2.0;
        }
    }

    // pre-calculate tangents, normals (e1, e2), etc.
    let mut xt = vec![[0.0; 3]; nsteps];
    let mut e1g = vec![[0.0; 3]; nsteps];
    let mut e2g = vec![[0.0; 3]; nsteps];
    let mut e1xe2 = vec![[0.0; 3]; nsteps];
    for is in 0..nsteps {
        let r = &ray[is];
        xt[is] = [r.x[0] - xs[0], r.x[1] - xs[1], r.x[2] - xs[2]]; // vector from the origin of the receiver plane to this point on the ray
        let (e1, e2) = ray_normal(r.t, r.phi, r.c);
        e1g[is] = e1;
        e2g[is] = e2;
        e1xe2[is] = [r.c * r.t[0], r.c * r.t[1], r.c * r.t[2]]; // unit tangent to ray
    }

    let (mut max_radius_m, mut max_radius_n) = (Vec::new(), Vec::new());
    if gaussian {
        for is in 0..nsteps - 1 {
            max_radius_m.push(BEAM_WINDOW * ray[is].q_hat[1].abs().max(ray[is + 1].q_hat[1].abs()));
            max_radius_n.push(BEAM_WINDOW * ray[is].q_tilde[0].abs().max(ray[is + 1].q_tilde[0].abs()));
        }
    }
    // step lengths, to detect and skip duplicate points (happens at boundary reflection)
    let live: Vec<bool> = (1..nsteps)
        .map(|is| {
            let (a, b) = (&ray[is], &ray[is - 1]);
            let d = norm2(&[a.x[0] - b.x[0], a.x[1] - b.x[1], a.x[2] - b.x[2]]);
            if gaussian {
                d > 1.0e3 * spacing(a.x[0])
            } else {
                d > 1.0e-4_f32 as f64
            }
        })
        .collect();

    const TOL: f64 = 1.0e-3_f32 as f64;
    let ntheta = m.t_rcvr.len();
    let nrr = m.rr.len();

    // Everything below is laid out as plain arrays over the ray steps so that the per-step
    // arithmetic (which is done for every receiver depth and bearing, and almost never leads
    // to a contribution) runs in tight, branch-free loops. The operations and their order are
    // those of the original formulas, so the results are unchanged.
    let zr: Vec<f64> = ray.iter().map(|r| r.x[2]).collect();
    let ux: Vec<f64> = e1xe2.iter().map(|v| v[0]).collect();
    let uy: Vec<f64> = e1xe2.iter().map(|v| v[1]).collect();
    let uz: Vec<f64> = e1xe2.iter().map(|v| v[2]).collect();
    // xt . ( unit tangent ), without the depth term
    let pu: Vec<f64> = (0..nsteps).map(|is| xt[is][0] * ux[is] + xt[is][1] * uy[is]).collect();
    // the parts of the cross products xt x e1 and xt x e2 that do not depend on depth
    let c1a: Vec<f64> = (0..nsteps).map(|is| xt[is][1] * e1g[is][2]).collect();
    let c1b: Vec<f64> = (0..nsteps).map(|is| xt[is][0] * e1g[is][2]).collect();
    let c2a: Vec<f64> = (0..nsteps).map(|is| xt[is][1] * e2g[is][2]).collect();
    let c2b: Vec<f64> = (0..nsteps).map(|is| xt[is][0] * e2g[is][2]).collect();
    let e1x: Vec<f64> = e1g.iter().map(|v| v[0]).collect();
    let e1y: Vec<f64> = e1g.iter().map(|v| v[1]).collect();
    let e2x: Vec<f64> = e2g.iter().map(|v| v[0]).collect();
    let e2y: Vec<f64> = e2g.iter().map(|v| v[1]).collect();

    // per ( radial, step ): -t_rcvr . ( unit tangent ), and whether the step can be used
    let mut delta = vec![0.0; nsteps * ntheta];
    for (itheta, t) in m.t_rcvr.iter().enumerate() {
        for is in 0..nsteps {
            delta[is + nsteps * itheta] = -(t[0] * ux[is] + t[1] * uy[is]);
        }
    }

    let mut x1x = vec![0.0; nsteps];
    let mut x1y = vec![0.0; nsteps];
    let mut x2x = vec![0.0; nsteps];
    let mut x2y = vec![0.0; nsteps];
    let mut rnum = vec![0.0; nsteps];
    let mut mv = vec![0.0; nsteps];
    let mut nv = vec![0.0; nsteps];
    let mut rv = vec![0.0; nsteps];
    let mut irv = vec![0i32; nsteps];

    let rr0 = m.rr[0];
    let delta_r = m.delta_r;
    let hi = nrr as f64 - 1.0;

    for iz in 0..m.rz.len() {
        // vector from receiver to each step of ray, crossed with the ray normals
        let rz = m.rz[iz];
        for is in 0..nsteps {
            let xt2 = zr[is] - rz;
            x1x[is] = c1a[is] - xt2 * e1y[is];
            x1y[is] = xt2 * e1x[is] - c1b[is];
            x2x[is] = c2a[is] - xt2 * e2y[is];
            x2y[is] = xt2 * e2x[is] - c2b[is];
            rnum[is] = -(pu[is] + xt2 * uz[is]);
        }

        for (itheta, t_rcvr) in m.t_rcvr.iter().enumerate() {
            let (t0, t1) = (t_rcvr[0], t_rcvr[1]);
            let delta = &delta[nsteps * itheta..nsteps * (itheta + 1)];

            // *** coordinates of the intercept of each step's normal plane with the radial ***
            for is in 0..nsteps {
                let d = delta[is];
                mv[is] = (t0 * x1x[is] + t1 * x1y[is]) / d;
                nv[is] = -(t0 * x2x[is] + t1 * x2y[is]) / d;
                rv[is] = rnum[is] / d;
            }
            // index of nearest rcvr before normal, clamped to [ 0, NRr ]
            if delta_r == 0.0 {
                for is in 0..nsteps {
                    irv[is] = (rv[is] > rr0) as i32; // case of just a single receiver
                }
            } else {
                for is in 0..nsteps {
                    let v = ((rv[is] - rr0) / delta_r).floor();
                    irv[is] = v.max(-1.0).min(hi) as i32 + 1;
                }
            }

            // step along the beam ...
            // Most of the time the beam makes no contribution to a receiver
            for is in 1..nsteps {
                let ir_a = irv[is - 1] as i64;
                let ir_b = irv[is] as i64;
                if ir_a == ir_b || !live[is - 1] {
                    continue;
                }
                let delta_a = delta[is - 1];
                let delta_b = delta[is];
                if delta_a.abs() < TOL || delta_b.abs() < TOL {
                    continue; // ray normal || radial of rcvr line
                }
                let (m_a, m_b) = (mv[is - 1], mv[is]);
                let (n_a, n_b) = (nv[is - 1], nv[is]);
                let (r_a, r_b) = (rv[is - 1], rv[is]);
                // Possible contribution if max possible beamwidth > min possible distance to receiver
                if gaussian
                    && (!(max_radius_m[is - 1] > m_a.abs().min(m_b.abs()) || m_a * m_b < 0.0)
                        || !(max_radius_n[is - 1] > n_a.abs().min(n_b.abs()) || n_a * n_b < 0.0))
                {
                    continue;
                }

                // *** Compute contributions to bracketed receivers ***
                let (r0, r1) = (&ray[is - 1], &ray[is]);
                let dq_tilde = [r1.q_tilde[0] - r0.q_tilde[0], r1.q_tilde[1] - r0.q_tilde[1]];
                let dq_hat = [r1.q_hat[0] - r0.q_hat[0], r1.q_hat[1] - r0.q_hat[1]];
                let dtau = r1.tau - r0.tau;

                let (first, last, step) = if ir_b > ir_a { (ir_a + 1, ir_b, 1) } else { (ir_a, ir_b + 1, -1) };
                let mut ir = first;
                loop {
                    let s = (m.rr[ir as usize - 1] - r_a) / (r_b - r_a);

                    // linear interpolation of q's
                    let q_tilde = [r0.q_tilde[0] + s * dq_tilde[0], r0.q_tilde[1] + s * dq_tilde[1]];
                    let q_hat = [r0.q_hat[0] + s * dq_hat[0], r0.q_hat[1] + s * dq_hat[1]];
                    let n = (n_a + s * (n_b - n_a)).abs(); // normal distance to ray
                    let mm = (m_a + s * (m_b - m_a)).abs(); // normal distance to ray

                    // represent (m, n) as a linear combination a q + b q
                    let det_q_int = q_tilde[0] * q_hat[1] - q_hat[0] * q_tilde[1]; // area of parallelogram formed by ray tube
                    if det_q_int != 0.0 {
                        let a = ((-q_hat[0] * mm + q_hat[1] * n) / det_q_int).abs();
                        let b = ((q_tilde[0] * mm - q_tilde[1] * n) / det_q_int).abs();
                        if gaussian || a.max(b) <= 1.0 {
                            let w = if gaussian {
                                (-0.5 * (a * a + b * b)).exp() // Gaussian
                            } else {
                                (1.0 - a) * (1.0 - b) // hat function: 1 on center, 0 on edge
                            };
                            let delay = r0.tau + s * dtau;
                            let cnst = r1.amp / det_q_int.abs().sqrt();
                            // phase shift at caustics
                            let mut phase_int = r0.phase + kmah[is - 1];
                            if caustic(det_q_int, r0.det_q) {
                                phase_int += PI / 2.0;
                            }
                            sink.apply(
                                &Contribution3 { itheta, iz, ir: ir as usize - 1, is: is + 1, amp: cnst * w, phase_int, delay, cnst, w },
                                ray,
                            );
                        }
                    }
                    if ir == last {
                        break;
                    }
                    ir += step;
                }
            }
        }
    }
}

/// `Influence3DGeoHatCart` and `Influence3DGeoGaussianCart`: geometrically-spreading beams
/// with a hat or Gaussian shape, in Cartesian coordinates.
pub fn influence3d_geo_cart<S: Sink3>(m: &Model3D, xs: [f64; 3], ray: &mut [Ray3DPt], alpha: f64, gaussian: bool, sink: &mut S) {
    let nsteps = ray.len();
    if nsteps < 2 {
        return;
    }
    let mut ratio1 = alpha.cos().abs().sqrt() * (m.dalpha * m.dbeta).sqrt() / ray[0].c;
    if gaussian {
        ratio1 /= 2.0 * PI;
    }
    scale_beam(ray, ratio1, alpha, m.dalpha, m.dbeta); // scaling for geometric beams
    let ray: &[Ray3DPt] = ray;

    let rr = m.rr;
    let nrr = rr.len();
    let nrz = m.rz.len();
    // receiver depths are sorted, which lets the depth loop be cut to the beam's window
    let sorted = m.rz.windows(2).all(|w| w[0] <= w[1]);

    let mut phase = 0.0;
    let mut det_q_old = ray[0].det_q; // used to track phase changes at caustics (rotations of Det_Q)

    let mut r_a = 0.0; // range of ray point
    let mut ir = 0usize; // index of receiver

    for is in 1..nsteps {
        let (r0, r1) = (&ray[is - 1], &ray[is]);
        // Compute nearest rcvr before normal
        let r_b = norm2(&[r1.x[0] - xs[0], r1.x[1] - xs[1]]); // range of ray point

        if (r_b - r_a).abs() > 1.0e3 * spacing(r_a) {
            // initialize the index of the receiver range
            if is == 1 {
                ir = if r_b > r_a { 0 } else { nrr - 1 }; // ray is moving outward / inward in range
            }

            let x_ray = r0.x;

            // compute normalized tangent (we need it to measure the step length)
            let rayt = [r1.x[0] - r0.x[0], r1.x[1] - r0.x[1], r1.x[2] - r0.x[2]];
            let rlen = norm2(&rayt);

            if rlen > 1.0e3 * spacing(r1.x[0]) {
                // Make sure this is not a duplicate point
                let urayt = [rayt[0] / rlen, rayt[1] / rlen, rayt[2] / rlen]; // unit tangent to ray
                let (e1, e2) = ray_normal_unit(urayt, r1.phi); // Get ray normals e1 and e2

                // phase shifts at caustics
                let det_q = r0.det_q;
                if caustic(det_q, det_q_old) {
                    phase += PI / 2.0;
                }
                det_q_old = det_q;

                let l1 = norm2(&r0.q_tilde).max(norm2(&r1.q_tilde)); // beamwidths
                let l2 = norm2(&r0.q_hat).max(norm2(&r1.q_hat));
                let l_diag = (l1 * l1 + l2 * l2).sqrt(); // worst case is when rectangle is rotated to catch the hypotenuse

                let n_ray_theta = [-urayt[1], urayt[0]]; // normal to the ray in the horizontal receiver plane

                // *** Compute contributions to bracketed receivers ***
                let dq_tilde = [r1.q_tilde[0] - r0.q_tilde[0], r1.q_tilde[1] - r0.q_tilde[1]];
                let dq_hat = [r1.q_hat[0] - r0.q_hat[0], r1.q_hat[1] - r0.q_hat[1]];
                let dtau = r1.tau - r0.tau;
                let (zlo, zhi) = (r0.x[2].min(r1.x[2]), r0.x[2].max(r1.x[2]));

                loop {
                    // is r( ir ) contained in [ rA, rB ]? Then compute beam influence
                    if rr[ir] >= r_a.min(r_b) && rr[ir] < r_a.max(r_b) {
                        for (itheta, t_rcvr) in m.t_rcvr.iter().enumerate() {
                            let x_rcvr = [xs[0] + rr[ir] * t_rcvr[0], xs[1] + rr[ir] * t_rcvr[1]];
                            // normal distance from rcvr to ray segment
                            let m_prime = dot2([x_rcvr[0] - x_ray[0], x_rcvr[1] - x_ray[1]], n_ray_theta).abs();
                            if !gaussian && m_prime > l_diag {
                                continue;
                            }

                            // The set of possible receivers is a ring. Extrapolating the beam backwards
                            // produces contributions that have the proper range but are 180 degrees
                            // away from this segment of the ray: skip those
                            let s = dot2([x_rcvr[0] - xs[0], x_rcvr[1] - xs[1]], [x_ray[0] - xs[0], x_ray[1] - xs[1]]);
                            if s < 0.0 {
                                continue;
                            }

                            // calculate z-limits for the beam
                            let e_theta = [-t_rcvr[1], t_rcvr[0]]; // normal to the vertical receiver plane
                            let n_ray_z3 = urayt[0] * e_theta[1] - urayt[1] * e_theta[0]; // normal to the ray in the vertical receiver plane
                            if n_ray_z3.abs() < 1.0e-9 {
                                continue; // avoid divide by zero
                            }
                            let l_z = if gaussian { BEAM_WINDOW * l_diag / n_ray_z3.abs() } else { l_diag / n_ray_z3.abs() };
                            let zmin = zlo - l_z; // min depth of ray segment
                            let zmax = zhi + l_z; // max depth of ray segment

                            let (iz0, iz1) = if sorted && !zmin.is_nan() && !zmax.is_nan() {
                                (m.rz.partition_point(|&z| z < zmin), m.rz.partition_point(|&z| z <= zmax))
                            } else {
                                (0, nrz)
                            };
                            // the parts of the dot products with the ray tangent and normals that
                            // do not depend on the receiver depth
                            let (dx, dy) = (x_rcvr[0] - x_ray[0], x_rcvr[1] - x_ray[1]);
                            let pt = dx * urayt[0] + dy * urayt[1];
                            let pe1 = dx * e1[0] + dy * e1[1];
                            let pe2 = dx * e2[0] + dy * e2[1];
                            for iz in iz0..iz1 {
                                let z = m.rz[iz];
                                if z < zmin || z > zmax {
                                    continue;
                                }
                                let dz = z - x_ray[2];

                                // linear interpolation of q's
                                // ( s can be outside [0, 1] when the beam is extrapolated outside the ray segment )
                                let s = (pt + dz * urayt[2]) / rlen; // proportional distance along ray
                                let q_tilde = [r0.q_tilde[0] + s * dq_tilde[0], r0.q_tilde[1] + s * dq_tilde[1]];
                                let q_hat = [r0.q_hat[0] + s * dq_hat[0], r0.q_hat[1] + s * dq_hat[1]];

                                // beamwidths are the lengths of the vectors ( only tested against zero )
                                let l1_zero = q_tilde[0] == 0.0 && q_tilde[1] == 0.0;
                                let l2_zero = q_hat[0] == 0.0 && q_hat[1] == 0.0;

                                let n = (pe1 + dz * e1[2]).abs(); // normal distance to ray
                                let mm = (pe2 + dz * e2[2]).abs(); // normal distance to ray

                                // represent (m, n) as a linear combination a q + b q
                                let det_q_int = q_tilde[0] * q_hat[1] - q_hat[0] * q_tilde[1]; // area of parallelogram formed by ray tube
                                if det_q_int == 0.0 {
                                    continue;
                                }
                                let a = ((-q_hat[0] * mm + q_hat[1] * n) / det_q_int).abs();
                                let b = ((q_tilde[0] * mm - q_tilde[1] * n) / det_q_int).abs();

                                // receiver is outside the beam?
                                let out = if gaussian { a + b > BEAM_WINDOW } else { a.max(b) > 1.0 };
                                if out || l1_zero || l2_zero {
                                    continue;
                                }

                                // travel time (real part) extrapolated, absorption (imaginary part) only interpolated within the segment
                                let delay = r0.tau + C64::new(s * dtau.re, s.max(0.0).min(1.0) * dtau.im);

                                // phase shift at caustics
                                let mut phase_int = r0.phase + phase;
                                if caustic(det_q_int, det_q_old) {
                                    phase_int += PI / 2.0;
                                }

                                let cnst = r1.amp / det_q_int.abs().sqrt();
                                let w = if gaussian {
                                    (-0.5 * (a * a + b * b)).exp() // Gaussian
                                } else {
                                    (1.0 - a) * (1.0 - b) // hat function: 1 on center, 0 on edge
                                };
                                sink.apply(&Contribution3 { itheta, iz, ir, is: is + 1, amp: cnst * w, phase_int, delay, cnst, w }, ray);
                            }
                        }
                    }

                    // bump receiver index, ir, towards rB
                    let ir_tt;
                    if rr[ir] < r_b {
                        if ir + 1 >= nrr {
                            break; // jump out of the search and go to next step on ray
                        }
                        ir_tt = ir + 1; // bump right
                        if rr[ir_tt] >= r_b {
                            break;
                        }
                    } else {
                        if ir == 0 {
                            break; // jump out of the search and go to next step on ray
                        }
                        ir_tt = ir - 1; // bump left
                        if rr[ir_tt] <= r_b {
                            break;
                        }
                    }
                    ir = ir_tt;
                }
            }
        }
        r_a = r_b;
    }
}

/// `ScalePressure3D`: for an incoherent run, convert intensity to pressure.
pub fn scale_pressure3d(p: &mut [C64], coherent: bool) {
    if !coherent {
        for v in p.iter_mut() {
            *v = C64::new(v.re.sqrt(), 0.0);
        }
    }
}
