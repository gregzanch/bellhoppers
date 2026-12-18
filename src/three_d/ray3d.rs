//! Tracing a single beam in BELLHOP3D: the full 3D tracer (`Step3D`, `Reflect3D`,
//! `TraceRay3D`) and the Nx2D tracer that follows a ray in a vertical plane through a 3D
//! environment (`Step2D`, `Reflect2D`, `TraceRay2D` of BELLHOP3D).

use super::bdry3d::{Bdry3D, SegState};
use crate::atten::AttenParams;
use crate::env::{BeamBox, Environment};
use crate::error::{BhError, Result};
use crate::math::{cdiv, cross3, csqrt, dot2, dot3, norm2, rdiv, C64, CI, DEG_RAD, PI, RAD_DEG};
use crate::ray::{HsRt, Model2D, Ray2DPt, MAX_N};
use crate::refcoef::{interpolate_refl_coef, ReflCoef};
use crate::ssp::{Ssp, SspSeg, SspVal2, SspVal3};

/// One point of a 3D ray (`ray3DPt`).
#[derive(Debug, Clone, Copy, Default)]
pub struct Ray3DPt {
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
    /// Ray coordinate ( x, y, z ).
    pub x: [f64; 3],
    /// Scaled tangent to the ray; `c * t` is the unit tangent.
    pub t: [f64; 3],
    /// Dynamic ray tracing variables in ray-centered coordinates.
    pub p_tilde: [f64; 2],
    pub q_tilde: [f64; 2],
    pub p_hat: [f64; 2],
    pub q_hat: [f64; 2],
    pub det_q: f64,
    /// Torsion angle of the ray-centered frame.
    pub phi: f64,
    pub c: f64,
    pub amp: f64,
    pub phase: f64,
    pub tau: C64,
}

/// Everything a BELLHOP3D run needs, prepared once (the set-up part of `BellhopCore`).
pub struct Model3D<'a> {
    pub env: &'a Environment,
    /// The 2D view of the same environment: beam fan, receivers and the 2D influence code
    /// used by Nx2D runs.
    pub m2: Model2D<'a>,
    pub ssp: &'a Ssp,
    pub atten: &'a AttenParams,
    pub top: Bdry3D,
    pub bot: Bdry3D,
    pub r_top: &'a [ReflCoef],
    pub r_bot: &'a [ReflCoef],
    pub freq: f64,
    pub omega: f64,
    pub deltas: f64,
    pub bx: BeamBox,
    /// Declination angles (radians) and spacing.
    pub alpha: Vec<f64>,
    pub dalpha: f64,
    /// Azimuthal angles (radians) and spacing.
    pub beta: Vec<f64>,
    pub dbeta: f64,
    pub run_type: [u8; 7],
    pub beam_kind: [u8; 4],
    pub top_depth: f64,
    pub bot_depth: f64,
    pub rz: Vec<f64>,
    pub rr: &'a [f64],
    pub delta_r: f64,
    /// Tangents along the receiver bearing lines.
    pub t_rcvr: Vec<[f64; 2]>,
    /// The region covered by both the altimetry and the bathymetry.
    pub xlim: [f64; 2],
    pub ylim: [f64; 2],
}

impl<'a> Model3D<'a> {
    pub fn new(env: &'a Environment) -> Result<Model3D<'a>> {
        let d3 = env
            .d3
            .as_ref()
            .ok_or_else(|| BhError::fatal("BELLHOP3D", "the environment was not set up for a 3D run"))?;
        let m2 = Model2D::new(env)?;
        let run_type = env.beam.run_type;
        if run_type[4] == b'I' {
            return Err(BhError::fatal("BELLHOP3D", "Irregular receiver grid (RunType( 5 : 5 ) = 'I') is not supported; use 'R'"));
        }
        if env.ssp.kind == b'Q' {
            return Err(BhError::fatal("BELLHOP3D: EvaluateSSP3D", "Invalid profile option"));
        }
        let beta: Vec<f64> = env.angles.beta.iter().map(|b| DEG_RAD * b).collect();
        let nbeta = beta.len();
        if nbeta == 0 {
            return Err(BhError::fatal("BELLHOP3D", "No beam bearing angles were given"));
        }
        let dbeta = if nbeta != 1 { (beta[nbeta - 1] - beta[0]) / (nbeta as f64 - 1.0) } else { 0.0 };
        if run_type[5] == b'3' && run_type[0] != b'R' && dbeta == 0.0 {
            return Err(BhError::fatal("ReadRayBearingAngles", "Field calculations need at least two distinct bearing angles (Dbeta = 0)"));
        }
        if run_type[5] == b'2' && run_type[0] != b'R' && nbeta != env.pos.theta.len() {
            return Err(BhError::fatal("BELLHOP3D", "Nx2D runs need one beam bearing per receiver bearing"));
        }

        let top = d3.top.clone();
        let mut bot = d3.bot.clone();
        if bot.kind[1] == b'L' {
            for p in bot.provinces.iter_mut() {
                p.cp = env.atten.crci(1.0e20, p.alpha_r, p.alpha_i, env.freq, env.freq, env.atten_unit)?;
                p.cs = env.atten.crci(1.0e20, p.beta_r, p.beta_i, env.freq, env.freq, env.atten_unit)?;
            }
        }
        let xlim = [bot.gx[0].max(top.gx[0]), bot.gx[bot.nx - 1].min(top.gx[top.nx - 1])];
        let ylim = [bot.gy[0].max(top.gy[0]), bot.gy[bot.ny - 1].min(top.gy[top.ny - 1])];
        let t_rcvr = env.pos.theta.iter().map(|th| [(DEG_RAD * th).cos(), (DEG_RAD * th).sin()]).collect();

        Ok(Model3D {
            env,
            ssp: &env.ssp,
            atten: &env.atten,
            top,
            bot,
            r_top: &env.r_top,
            r_bot: &env.r_bot,
            freq: m2.freq,
            omega: m2.omega,
            deltas: m2.deltas,
            bx: env.beam.bx,
            alpha: m2.alpha.clone(),
            dalpha: m2.dalpha,
            beta,
            dbeta,
            run_type,
            beam_kind: env.beam.kind,
            top_depth: env.top.depth,
            bot_depth: env.bot.depth,
            rz: m2.rz.clone(),
            rr: &env.pos.rr,
            delta_r: env.pos.delta_r,
            t_rcvr,
            xlim,
            ylim,
            m2,
        })
    }
}

/// The mutable state that the Fortran code keeps in module variables while tracing a ray.
#[derive(Debug, Clone)]
pub struct State3 {
    pub seg: SspSeg,
    pub top: SegState,
    pub bot: SegState,
    pub top_hs: HsRt,
    pub bot_hs: HsRt,
    /// Number of sequential small steps (`iSmallStepCtr`).
    pub small: i32,
    /// The SSP at the end point of the last step, which is where the next step starts
    /// (the segment search is in the same state, so the evaluation would repeat exactly).
    last3: ([f64; 3], SspVal3),
    last2: ([f64; 2], SspVal2),
}

impl State3 {
    pub fn new(m: &Model3D) -> State3 {
        State3 {
            seg: SspSeg::default(),
            top: SegState::new(&m.top),
            bot: SegState::new(&m.bot),
            top_hs: m.m2.top_hs,
            bot_hs: m.m2.bot_hs,
            small: 0,
            last3: ([f64::NAN; 3], SspVal3::default()),
            last2: ([f64::NAN; 2], SspVal2::default()),
        }
    }

    /// `GetTopSeg3D` and `GetBotSeg3D` for the point `x`, then the geoacoustics of the
    /// bottom province under it. Returns `false` when the ray escaped the region where
    /// the boundaries are defined.
    #[inline]
    fn locate(&mut self, m: &Model3D, x: [f64; 3]) -> Result<bool> {
        self.top.update(&m.top, x);
        if !self.top.ok() && !(self.top.x[2].is_nan() || self.top.n.iter().any(|v| v.is_nan())) {
            return Err(BhError::fatal("BELLHOP3D: GetTopSeg3D", "Ray entered a segment where Altimetry is undefined"));
        }
        self.bot.update(&m.bot, x);
        Ok(self.top.ok() && self.bot.ok())
    }

    #[inline]
    fn province(&mut self, m: &Model3D) {
        if m.bot.kind[1] == b'L' && !m.bot.provinces.is_empty() {
            let iprov = m.bot.at(self.bot.ix, self.bot.iy).province;
            if iprov >= 1 {
                let p = &m.bot.provinces[iprov - 1];
                self.bot_hs.cp = p.cp;
                self.bot_hs.cs = p.cs;
                self.bot_hs.rho = p.rho;
                self.bot_hs.vr = p.vr;
                self.bot_hs.alpha2_f = p.alpha2_f;
            }
        }
    }
}

/// `RayNormal`: ray unit normals from the (not normalized) tangent `t`, the torsion `phi`
/// and the sound speed.
#[inline]
pub fn ray_normal(t: [f64; 3], phi: f64, c: f64) -> ([f64; 3], [f64; 3]) {
    let rl = norm2(&t[0..2]);
    if phi != 0.0 {
        let (s, co) = phi.sin_cos();
        (
            [(c * t[0] * t[2] * co + t[1] * s) / rl, (c * t[1] * t[2] * co - t[0] * s) / rl, -c * rl * co],
            [(c * t[0] * t[2] * s - t[1] * co) / rl, (c * t[1] * t[2] * s + t[0] * co) / rl, -c * rl * s],
        )
    } else {
        ([c * t[0] * t[2] / rl, c * t[1] * t[2] / rl, -c * rl], [-t[1] / rl, t[0] / rl, 0.0])
    }
}

/// `RayNormal_unit`: as [`ray_normal`] for a tangent that is already normalized.
#[inline]
pub fn ray_normal_unit(t: [f64; 3], phi: f64) -> ([f64; 3], [f64; 3]) {
    let rl = norm2(&t[0..2]);
    if phi != 0.0 {
        let (s, co) = phi.sin_cos();
        (
            [(t[0] * t[2] * co + t[1] * s) / rl, (t[1] * t[2] * co - t[0] * s) / rl, -rl * co],
            [(t[0] * t[2] * s - t[1] * co) / rl, (t[1] * t[2] * s + t[0] * co) / rl, -rl * s],
        )
    } else {
        ([t[0] * t[2] / rl, t[1] * t[2] / rl, -rl], [-t[1] / rl, t[0] / rl, 0.0])
    }
}

/// `ReduceStep3D`: reduce the step `h` to land on an SSP interface, a boundary, the edge of
/// a boundary or SSP segment, the diagonal of a boundary rectangle or the beam box.
#[inline]
#[allow(clippy::too_many_arguments)]
fn reduce_step3d(m: &Model3D, st: &mut State3, xs: [f64; 3], x0: [f64; 3], urayt: [f64; 3], iseg0: (usize, usize, usize), h: f64) -> f64 {
    const EPS: f64 = f64::EPSILON;
    let mut any = false; // set when any crossing below is detected
    let ssp = m.ssp;
    let (isegx0, isegy0, isegz0) = iseg0;
    let x = [x0[0] + h * urayt[0], x0[1] + h * urayt[1], x0[2] + h * urayt[2]]; // make a trial step

    // interface crossing in depth
    // Step reduction is not done for the top or bottom layer; instead the SSP is extrapolated
    let mut h_int = f64::MAX;
    if urayt[2].abs() > EPS {
        if ssp.z[isegz0] > x[2] && isegz0 > 0 {
            h_int = (ssp.z[isegz0] - x0[2]) / urayt[2];
            any = true;
        } else if ssp.z[isegz0 + 1] < x[2] && isegz0 + 2 < ssp.nz {
            h_int = (ssp.z[isegz0 + 1] - x0[2]) / urayt[2];
            any = true;
        }
    }

    let (topx, topn, botx, botn) = (st.top.x, st.top.n, st.bot.x, st.bot.n);
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];

    // top crossing
    let mut h_top = f64::MAX;
    if dot3(topn, sub(x, topx)) > EPS {
        h_top = -dot3(sub(x0, topx), topn) / dot3(urayt, topn);
        any = true;
    }

    // bottom crossing
    let mut h_bot = f64::MAX;
    if dot3(botn, sub(x, botx)) > EPS {
        h_bot = -dot3(sub(x0, botx), botn) / dot3(urayt, botn);
        any = true;
    }

    // top/bottom/ocean segment crossing in x
    // (the limits are only combined when the trial point is outside one of them,
    // which gives the same result as combining them first)
    let hseg = ssp.kind == b'H';
    let mut h_xseg = f64::MAX;
    if urayt[0].abs() > EPS {
        if x[0] < st.top.xseg[0] || x[0] < st.bot.xseg[0] || (hseg && x[0] < ssp.seg_x[isegx0]) {
            let mut lo = st.top.xseg[0].max(st.bot.xseg[0]);
            if hseg {
                lo = lo.max(ssp.seg_x[isegx0]);
            }
            h_xseg = -(x0[0] - lo) / urayt[0];
            any = true;
        } else if x[0] > st.top.xseg[1] || x[0] > st.bot.xseg[1] || (hseg && x[0] > ssp.seg_x[isegx0 + 1]) {
            let mut hi = st.top.xseg[1].min(st.bot.xseg[1]);
            if hseg {
                hi = hi.min(ssp.seg_x[isegx0 + 1]);
            }
            h_xseg = -(x0[0] - hi) / urayt[0];
            any = true;
        }
    }

    // top/bottom/ocean segment crossing in y
    let mut h_yseg = f64::MAX;
    if urayt[1].abs() > EPS {
        if x[1] < st.top.yseg[0] || x[1] < st.bot.yseg[0] || (hseg && x[1] < ssp.seg_y[isegy0]) {
            let mut lo = st.top.yseg[0].max(st.bot.yseg[0]);
            if hseg {
                lo = lo.max(ssp.seg_y[isegy0]);
            }
            h_yseg = -(x0[1] - lo) / urayt[1];
            any = true;
        } else if x[1] > st.top.yseg[1] || x[1] > st.bot.yseg[1] || (hseg && x[1] > ssp.seg_y[isegy0 + 1]) {
            let mut hi = st.top.yseg[1].min(st.bot.yseg[1]);
            if hseg {
                hi = hi.min(ssp.seg_y[isegy0 + 1]);
            }
            h_yseg = -(x0[1] - hi) / urayt[1];
            any = true;
        }
    }

    // triangle crossing within a top / bottom segment
    let mut diag = |bx: [f64; 3], deltax: f64, deltay: f64| -> f64 {
        let d = sub(x, bx); // vector from node to ray end
        let d0 = sub(x0, bx); // vector from node to ray origin
        let tri_n = [-deltay, deltax, 0.0];
        let (a0, a1) = (dot3(tri_n, d0), dot3(tri_n, d));
        if (a0 > 0.0 && a1 <= 0.0) || (a0 < 0.0 && a1 >= 0.0) {
            any = true;
            -dot3(d0, tri_n) / dot3(urayt, tri_n)
        } else {
            f64::MAX
        }
    };
    let h_top_diag = diag(topx, st.top.deltax, st.top.deltay);
    let h_bot_diag = diag(botx, st.bot.deltax, st.bot.deltay);

    // ray mask using a box centered at the source
    let mut h_boxx = f64::MAX;
    let mut h_boxy = f64::MAX;
    let mut h_boxz = f64::MAX;
    if (x[0] - xs[0]).abs() > m.bx.x {
        h_boxx = (m.bx.x - (x0[0] - xs[0]).abs()) / urayt[0].abs();
        any = true;
    }
    if (x[1] - xs[1]).abs() > m.bx.y {
        h_boxy = (m.bx.y - (x0[1] - xs[1]).abs()) / urayt[1].abs();
        any = true;
    }
    if x[2].abs() > m.bx.z {
        h_boxz = (m.bx.z - x0[2].abs()) / urayt[2].abs();
        any = true;
    }

    // take limit set by shortest distance to a crossing
    // (each limit is f64::MAX unless its crossing was detected, so the common case
    // of no crossing at all skips the chain of minimums)
    let mut h = if any {
        h.min(h_int).min(h_top).min(h_bot).min(h_xseg).min(h_yseg).min(h_top_diag).min(h_bot_diag).min(h_boxx).min(h_boxy).min(h_boxz)
    } else {
        h.min(f64::MAX)
    };
    if h < 1.0e-3 * m.deltas {
        // is it taking an infinitesimal step?
        h = 1.0e-3 * m.deltas; // make sure we make some motion
        st.small += 1; // keep a count of the number of sequential small steps
    } else {
        st.small = 0; // didn't do a small step so reset the counter
    }
    h
}

/// Second partials of c along the ray normals (`Get_c_partials`).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn c_partials(cxx: f64, cxy: f64, cxz: f64, cyy: f64, cyz: f64, czz: f64, e1: [f64; 3], e2: [f64; 3]) -> (f64, f64, f64) {
    let cnn = cxx * (e1[0] * e1[0]) + cyy * (e1[1] * e1[1]) + czz * (e1[2] * e1[2]) + 2.0 * cxy * e1[0] * e1[1] + 2.0 * cxz * e1[0] * e1[2] + 2.0 * cyz * e1[1] * e1[2];
    let cmn = cxx * e1[0] * e2[0]
        + cyy * e1[1] * e2[1]
        + czz * e1[2] * e2[2]
        + cxy * (e1[0] * e2[1] + e2[0] * e1[1])
        + cxz * (e1[0] * e2[2] + e2[0] * e1[2])
        + cyz * (e1[1] * e2[2] + e2[1] * e1[2]);
    let cmm = cxx * (e2[0] * e2[0]) + cyy * (e2[1] * e2[1]) + czz * (e2[2] * e2[2]) + 2.0 * cxy * e2[0] * e2[1] + 2.0 * cxz * e2[0] * e2[2] + 2.0 * cyz * e2[1] * e2[2];
    (cnn, cmn, cmm)
}

/// `Step3D`: a single step along the ray.
pub fn step3d(m: &Model3D, st: &mut State3, xs: [f64; 3], ray0: &Ray3DPt) -> Ray3DPt {
    let ssp = m.ssp;

    // *** Phase 1 (an Euler step)
    let s0 = if ray0.x == st.last3.0 { st.last3.1 } else { ssp.eval3(ray0.x, &mut st.seg) };
    let (c0, gradc0) = (s0.c, s0.gradc);
    let csq0 = c0 * c0;
    let urayt0 = [c0 * ray0.t[0], c0 * ray0.t[1], c0 * ray0.t[2]]; // unit tangent to ray
    // no horizontal gradient at the start of the step: those terms vanish exactly
    let flat0 = gradc0[0] == 0.0 && gradc0[1] == 0.0;

    let iseg0 = (st.seg.x, st.seg.y, st.seg.z); // make note of current layer

    let (e1, e2) = ray_normal_unit(urayt0, ray0.phi);
    let (cnn0, cmn0, cmm0) = c_partials(s0.cxx, s0.cxy, s0.cxz, s0.cyy, s0.cyz, s0.czz, e1, e2);

    let h = reduce_step3d(m, st, xs, ray0.x, urayt0, iseg0, m.deltas);
    let halfh = 0.5 * h; // first step of the modified polygon method is a half step

    let ray1_x = [ray0.x[0] + halfh * urayt0[0], ray0.x[1] + halfh * urayt0[1], ray0.x[2] + halfh * urayt0[2]];
    let ray1_t = if flat0 {
        [ray0.t[0], ray0.t[1], ray0.t[2] - halfh * gradc0[2] / csq0]
    } else {
        [ray0.t[0] - halfh * gradc0[0] / csq0, ray0.t[1] - halfh * gradc0[1] / csq0, ray0.t[2] - halfh * gradc0[2] / csq0]
    };
    let tsq0 = ray0.t[0] * ray0.t[0] + ray0.t[1] * ray0.t[1];
    let no_torsion0 = flat0 && tsq0 > 0.0 && ray0.t[2].is_finite();
    let phi_rate0 = |h: f64| h * (1.0 / c0) * ray0.t[2] * (ray0.t[1] * gradc0[0] - ray0.t[0] * gradc0[1]) / tsq0;
    let ray1_phi = if no_torsion0 { ray0.phi + 0.0 } else { ray0.phi + phi_rate0(halfh) };

    let cm0 = [[-cnn0 / csq0, -cmn0 / csq0], [-cmn0 / csq0, -cmm0 / csq0]];
    let matmul = |c: &[[f64; 2]; 2], q: [f64; 2]| [c[0][0] * q[0] + c[0][1] * q[1], c[1][0] * q[0] + c[1][1] * q[1]];
    let mq0t = matmul(&cm0, ray0.q_tilde);
    let mq0h = matmul(&cm0, ray0.q_hat);
    let ray1_p_tilde = [ray0.p_tilde[0] + halfh * mq0t[0], ray0.p_tilde[1] + halfh * mq0t[1]];
    let ray1_q_tilde = [ray0.q_tilde[0] + halfh * c0 * ray0.p_tilde[0], ray0.q_tilde[1] + halfh * c0 * ray0.p_tilde[1]];
    let ray1_p_hat = [ray0.p_hat[0] + halfh * mq0h[0], ray0.p_hat[1] + halfh * mq0h[1]];
    let ray1_q_hat = [ray0.q_hat[0] + halfh * c0 * ray0.p_hat[0], ray0.q_hat[1] + halfh * c0 * ray0.p_hat[1]];

    // *** Phase 2
    let s1 = ssp.eval3(ray1_x, &mut st.seg);
    let (c1, gradc1) = (s1.c, s1.gradc);
    let csq1 = c1 * c1;
    let urayt1 = [c1 * ray1_t[0], c1 * ray1_t[1], c1 * ray1_t[2]]; // unit tangent to ray

    let (e1, e2) = ray_normal_unit(urayt1, ray1_phi);
    let (cnn1, cmn1, cmm1) = c_partials(s1.cxx, s1.cxy, s1.cxz, s1.cyy, s1.cyz, s1.czz, e1, e2);

    let h = reduce_step3d(m, st, xs, ray0.x, urayt1, iseg0, h);

    // use blend of f' based on proportion of a full step used.
    let w1 = h / (2.0 * halfh);
    let w0 = 1.0 - w1;
    let hw0 = h * w0;
    let hw1 = h * w1;

    let tsq1 = ray1_t[0] * ray1_t[0] + ray1_t[1] * ray1_t[1];
    let flat1 = gradc1[0] == 0.0 && gradc1[1] == 0.0;
    let no_torsion1 = flat1 && tsq1 > 0.0 && ray1_t[2].is_finite();
    let cm1 = [[-cnn1 / csq1, -cmn1 / csq1], [-cmn1 / csq1, -cmm1 / csq1]];
    let mq1t = matmul(&cm1, ray1_q_tilde);
    let mq1h = matmul(&cm1, ray1_q_hat);

    let mut ray2 = Ray3DPt {
        x: [
            ray0.x[0] + hw0 * urayt0[0] + hw1 * urayt1[0],
            ray0.x[1] + hw0 * urayt0[1] + hw1 * urayt1[1],
            ray0.x[2] + hw0 * urayt0[2] + hw1 * urayt1[2],
        ],
        t: if flat0 && flat1 {
            [ray0.t[0], ray0.t[1], ray0.t[2] - hw0 * gradc0[2] / csq0 - hw1 * gradc1[2] / csq1]
        } else {
            [
                ray0.t[0] - hw0 * gradc0[0] / csq0 - hw1 * gradc1[0] / csq1,
                ray0.t[1] - hw0 * gradc0[1] / csq0 - hw1 * gradc1[1] / csq1,
                ray0.t[2] - hw0 * gradc0[2] / csq0 - hw1 * gradc1[2] / csq1,
            ]
        },
        tau: if s0.cimag == 0.0 && s1.cimag == 0.0 {
            C64::new(ray0.tau.re + hw0 / c0 + hw1 / c1, ray0.tau.im + 0.0 + 0.0)
        } else {
            ray0.tau + rdiv(hw0, C64::new(c0, s0.cimag)) + rdiv(hw1, C64::new(c1, s1.cimag))
        },
        phi: if no_torsion0 && no_torsion1 {
            ray0.phi + 0.0 + 0.0
        } else {
            ray0.phi + phi_rate0(hw0) + hw1 * (1.0 / c1) * ray1_t[2] * (ray1_t[1] * gradc1[0] - ray1_t[0] * gradc1[1]) / tsq1
        },
        amp: ray0.amp,
        phase: ray0.phase,
        num_top_bnc: ray0.num_top_bnc,
        num_bot_bnc: ray0.num_bot_bnc,
        p_tilde: [ray0.p_tilde[0] + hw0 * mq0t[0] + hw1 * mq1t[0], ray0.p_tilde[1] + hw0 * mq0t[1] + hw1 * mq1t[1]],
        q_tilde: [
            ray0.q_tilde[0] + hw0 * c0 * ray0.p_tilde[0] + hw1 * c1 * ray1_p_tilde[0],
            ray0.q_tilde[1] + hw0 * c0 * ray0.p_tilde[1] + hw1 * c1 * ray1_p_tilde[1],
        ],
        p_hat: [ray0.p_hat[0] + hw0 * mq0h[0] + hw1 * mq1h[0], ray0.p_hat[1] + hw0 * mq0h[1] + hw1 * mq1h[1]],
        q_hat: [
            ray0.q_hat[0] + hw0 * c0 * ray0.p_hat[0] + hw1 * c1 * ray1_p_hat[0],
            ray0.q_hat[1] + hw0 * c0 * ray0.p_hat[1] + hw1 * c1 * ray1_p_hat[1],
        ],
        det_q: 0.0,
        c: 0.0,
    };

    // If we crossed an interface, apply jump condition
    let s2 = ssp.eval3(ray2.x, &mut st.seg);
    let c2 = s2.c;
    ray2.c = c2;
    st.last3 = (ray2.x, s2);

    if (st.seg.x, st.seg.y, st.seg.z) != iseg0 && matches!(ssp.kind, b'N' | b'C' | b'Q' | b'H') {
        let gradcjump = [s2.gradc[0] - gradc0[0], s2.gradc[1] - gradc0[1], s2.gradc[2] - gradc0[2]]; // precise only for c-linear layers
        let sign = |v: f64| if v.is_sign_negative() { -1.0 } else { 1.0 };
        let n_bdry = if st.seg.z != iseg0.2 {
            [0.0, 0.0, -sign(ray2.t[2])] // inward normal to layer
        } else if st.seg.x != iseg0.0 {
            [-sign(ray2.t[0]), 0.0, 0.0] // inward normal to x-segment
        } else {
            [0.0, -sign(ray2.t[1]), 0.0] // inward normal to y-segment
        };

        // *** CurvatureCorrection: correct p-q due to jumps in the gradient of the sound speed
        let th = dot3(ray2.t, n_bdry); // component of ray tangent, normal to boundary
        let mut t_bdry = [ray2.t[0] - th * n_bdry[0], ray2.t[1] - th * n_bdry[1], ray2.t[2] - th * n_bdry[2]];
        let l = norm2(&t_bdry);
        t_bdry = [t_bdry[0] / l, t_bdry[1] / l, t_bdry[2] / l]; // unit boundary tangent
        let tg = dot3(ray2.t, t_bdry); // component of ray tangent, along the boundary

        let urayt = [c2 * ray2.t[0], c2 * ray2.t[1], c2 * ray2.t[2]]; // unit tangent to ray
        let mut rayn2 = cross3(urayt, n_bdry); // ray tangent x boundary normal gives refl. plane normal
        let l = norm2(&rayn2);
        rayn2 = [rayn2[0] / l, rayn2[1] / l, rayn2[2] / l];
        let cr = cross3(urayt, rayn2);
        let rayn1 = [-cr[0], -cr[1], -cr[2]]; // ray tangent x refl. plane normal is first ray normal

        // normal and tangential derivatives of the sound speed
        let cn1jump = dot3(gradcjump, rayn1);
        let cn2jump = dot3(gradcjump, rayn2);
        let csjump = dot3(gradcjump, urayt);

        let rm = tg / th; // this is tan( alpha ) where alpha is the angle of incidence
        let r1 = rm * (2.0 * cn1jump - rm * csjump) / (c2 * c2);
        let r2 = rm * cn2jump / (c2 * c2);

        let (e1, e2) = ray_normal_unit(urayt, ray2.phi);
        let rot = rot_mat(rayn1, rayn2, e1, e2);

        // rotate p-q values in e1, e2 system, onto rayn1, rayn2 system
        let (p_tilde_in, p_hat_in, q_tilde_in, q_hat_in) = rotate_in(&rot, &ray2);

        // here's the actual curvature change
        let p_tilde_out = [p_tilde_in[0] - q_tilde_in[0] * r1 - q_hat_in[0] * r2, p_tilde_in[1] - q_tilde_in[1] * r1 - q_hat_in[1] * r2];
        let p_hat_out = [p_hat_in[0] - q_tilde_in[0] * r2, p_hat_in[1] - q_tilde_in[1] * r2];

        // rotate p back to e1, e2 system, q does not change ( RotMat^(-1) = RotMat^T )
        ray2.p_tilde = [rot[0][0] * p_tilde_out[0] + rot[1][0] * p_hat_out[0], rot[0][0] * p_tilde_out[1] + rot[1][0] * p_hat_out[1]];
        ray2.p_hat = [rot[0][1] * p_tilde_out[0] + rot[1][1] * p_hat_out[0], rot[0][1] * p_tilde_out[1] + rot[1][1] * p_hat_out[1]];
    }
    ray2
}

#[inline(always)]
fn rot_mat(rayn1: [f64; 3], rayn2: [f64; 3], e1: [f64; 3], e2: [f64; 3]) -> [[f64; 2]; 2] {
    let r12 = dot3(rayn1, e2);
    [[dot3(rayn1, e1), r12], [-r12, dot3(rayn2, e2)]]
}

#[inline(always)]
#[allow(clippy::type_complexity)]
fn rotate_in(rot: &[[f64; 2]; 2], ray: &Ray3DPt) -> ([f64; 2], [f64; 2], [f64; 2], [f64; 2]) {
    let f = |a: [f64; 2], b: [f64; 2], r: [f64; 2]| [r[0] * a[0] + r[1] * b[0], r[0] * a[1] + r[1] * b[1]];
    (
        f(ray.p_tilde, ray.p_hat, rot[0]),
        f(ray.p_tilde, ray.p_hat, rot[1]),
        f(ray.q_tilde, ray.q_hat, rot[0]),
        f(ray.q_tilde, ray.q_hat, rot[1]),
    )
}

/// What a boundary does to the amplitude and phase of a ray (the part of `Reflect2D` /
/// `Reflect3D` that depends on the boundary condition).
pub(crate) struct ReflAmp {
    pub amp: f64,
    pub phase: f64,
    /// A half-space reflection that did not kill the ray (the beam shift applies to it).
    pub half_space_alive: bool,
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn reflect_amp(
    atten: &AttenParams,
    freq: f64,
    omega: f64,
    hs: &mut HsRt,
    refc: &[ReflCoef],
    tg: f64,
    th: f64,
    c: f64,
    rho: f64,
    amp: f64,
    phase: f64,
) -> Result<ReflAmp> {
    match hs.bc {
        b'R' => Ok(ReflAmp { amp, phase, half_space_alive: false }),
        b'V' => Ok(ReflAmp { amp, phase: phase + PI, half_space_alive: false }),
        b'F' => {
            let mut theta = RAD_DEG * th.atan2(tg).abs(); // angle of incidence (relative to normal to bathymetry)
            if theta > 90.0 {
                theta = 180.0 - theta; // reflection coefficient is symmetric about 90 degrees
            }
            let (r, phi) = interpolate_refl_coef(theta, refc);
            Ok(ReflAmp { amp: amp * r, phase: phase + phi, half_space_alive: false })
        }
        b'A' | b'G' => {
            let kx = C64::new(omega * tg, 0.0); // wavenumber in direction parallel to bathymetry
            let kz = C64::new(omega * th, 0.0); // wavenumber in direction perpendicular to bathymetry (in ocean)

            if hs.bc == b'G' {
                // grain-size option: sound speed in sediment from the speed ratio
                let alpha_r = hs.vr * c;
                let alpha_i = hs.alpha2_f * (hs.vr * c / 1000.0) * 10f64.ln() / (40.0 * PI); // loss parameter
                hs.cp = atten.crci(0.0, alpha_r, alpha_i, freq, freq, *b"L ")?;
                hs.cs = C64::new(0.0, 0.0);
            }

            let (f, g);
            if hs.cs.re > 0.0 {
                // elastic medium
                let (wcs, wcp) = (rdiv(omega, hs.cs), rdiv(omega, hs.cp));
                let kzs2 = kx * kx - wcs * wcs;
                let kzp2 = kx * kx - wcp * wcp;
                let kzs = csqrt(kzs2);
                let kzp = csqrt(kzp2);
                let mu = hs.rho * hs.cs * hs.cs;

                let y2 = ((kzs2 + kx * kx) * (kzs2 + kx * kx) - 4.0 * kzs * kzp * kx * kx) * mu;
                let y4 = kzp * (kx * kx - kzs2);

                f = omega * omega * y4;
                g = y2;
            } else {
                let wcp = rdiv(omega, hs.cp);
                let mut kzp = csqrt(kx * kx - wcp * wcp);
                // different compilers return different branches of the SQRT for negative reals
                if kzp.re == 0.0 && kzp.im < 0.0 {
                    kzp = -kzp;
                }
                f = kzp;
                g = C64::new(hs.rho, 0.0);
            }

            let refl = cdiv(-(rho * f - CI * kz * g), rho * f + CI * kz * g); // complex reflection coef.

            if refl.norm() < 1.0e-5_f32 as f64 {
                // kill a ray that has lost its energy in reflection
                Ok(ReflAmp { amp: 0.0, phase, half_space_alive: false })
            } else {
                Ok(ReflAmp { amp: refl.norm() * amp, phase: phase + refl.im.atan2(refl.re), half_space_alive: true })
            }
        }
        _ => Err(BhError::fatal("Reflect", "Unknown boundary condition type")),
    }
}

/// `Reflect3D`: reflect the ray point `ray` off a boundary with normal `n_bdry` and
/// curvatures `z_xx`, `z_xy`, `z_yy`.
#[allow(clippy::too_many_arguments)]
pub fn reflect3d(m: &Model3D, seg: &mut SspSeg, ray: &Ray3DPt, hs: &mut HsRt, n_bdry: [f64; 3], z: [f64; 3], refc: &[ReflCoef]) -> Result<Ray3DPt> {
    let kappa = [[z[0] / 2.0, z[1] / 2.0], [z[1] / 2.0, z[2] / 2.0]];

    // get normal and tangential components of ray in the reflecting plane
    let th = dot3(ray.t, n_bdry); // component of ray tangent normal to boundary
    let mut t_bdry = [ray.t[0] - th * n_bdry[0], ray.t[1] - th * n_bdry[1], ray.t[2] - th * n_bdry[2]];
    let l = norm2(&t_bdry);
    t_bdry = [t_bdry[0] / l, t_bdry[1] / l, t_bdry[2] / l];
    let tg = dot3(ray.t, t_bdry); // component of ray tangent along the boundary

    let s = m.ssp.eval3(ray.x, seg);
    let (c, gradc, rho) = (s.c, s.gradc, s.rho);

    let mut out = Ray3DPt {
        num_top_bnc: ray.num_top_bnc,
        num_bot_bnc: ray.num_bot_bnc,
        x: ray.x,
        t: [ray.t[0] - 2.0 * th * n_bdry[0], ray.t[1] - 2.0 * th * n_bdry[1], ray.t[2] - 2.0 * th * n_bdry[2]], // changing the ray direction
        tau: ray.tau,
        c,
        ..Default::default()
    };

    // *** CurvatureCorrection2
    {
        // given the ray tangent vector (not normalized) and the unit normal to the bdry
        // calculate a unit tangent and the two ray normals
        let tangent_normals = |t3: [f64; 3]| -> ([f64; 3], [f64; 3], [f64; 3]) {
            let rayt = [c * t3[0], c * t3[1], c * t3[2]]; // unit tangent to ray
            let cr = cross3(rayt, n_bdry);
            let mut rayn2 = [-cr[0], -cr[1], -cr[2]]; // ray tangent x boundary normal gives refl. plane normal
            let l = norm2(&rayn2);
            rayn2 = [rayn2[0] / l, rayn2[1] / l, rayn2[2] / l]; // unit normal to refl. plane
            let cr = cross3(rayt, rayn2);
            (rayt, [-cr[0], -cr[1], -cr[2]], rayn2) // ray tangent x refl. plane normal is first ray normal
        };
        let (rayt, rayn1, rayn2) = tangent_normals(ray.t); // incident
        let (rayt_tilde, rayn1_tilde, rayn2_tilde) = tangent_normals(out.t); // reflected

        // rotation matrix to get surface curvature in and perpendicular to the reflection plane
        // ( only the first two elements of the vectors: the projection in the x-y plane )
        let lt = norm2(&rayt[0..2]);
        let ln = norm2(&rayn2[0..2]);
        let t_rot = [rayt[0] / lt, rayt[1] / lt];
        let n_rot = [rayn2[0] / ln, rayn2[1] / ln];
        // RotMat( :, 1 ) = t_rot, RotMat( :, 2 ) = n_rot
        let rm = [[t_rot[0], n_rot[0]], [t_rot[1], n_rot[1]]];

        // DMat = RotMat^T * ( 2 kappaMat ) * RotMat (see Popov 1977 for the definition of DMat)
        let k2 = [[2.0 * kappa[0][0], 2.0 * kappa[0][1]], [2.0 * kappa[1][0], 2.0 * kappa[1][1]]];
        let mut tmp = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                tmp[i][j] = k2[i][0] * rm[0][j] + k2[i][1] * rm[1][j];
            }
        }
        let mut dm = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                dm[i][j] = rm[0][i] * tmp[0][j] + rm[1][i] * tmp[1][j];
            }
        }

        // normal and tangential derivatives of the sound speed
        let cn1jump = dot3(gradc, [-rayn1_tilde[0] - rayn1[0], -rayn1_tilde[1] - rayn1[1], -rayn1_tilde[2] - rayn1[2]]);
        let cn2jump = dot3(gradc, [-rayn2_tilde[0] - rayn2[0], -rayn2_tilde[1] - rayn2[1], -rayn2_tilde[2] - rayn2[2]]);
        let csjump = -dot3(gradc, [rayt_tilde[0] - rayt[0], rayt_tilde[1] - rayt[1], rayt_tilde[2] - rayt[2]]);

        // Tg, Th need to be multiplied by c to normalize the tangent; hence, c^2 below
        let rmm = tg / th; // this is tan( alpha ) where alpha is the angle of incidence
        let r1 = 2.0 / (c * c) * dm[0][0] / th + rmm * (2.0 * cn1jump - rmm * csjump) / (c * c);
        let r2 = 2.0 / c * dm[0][1] * (if (-th).is_sign_negative() { -1.0 } else { 1.0 }) + rmm * cn2jump / (c * c);
        let r3 = 2.0 * dm[1][1] * th;

        let (e1, e2) = ray_normal(ray.t, ray.phi, ray.c);

        // rotate p-q from e1, e2 system, onto rayn1, rayn2 system
        let rot = rot_mat(rayn1, rayn2, e1, e2);
        let (p_tilde_in, p_hat_in, q_tilde_in, q_hat_in) = rotate_in(&rot, ray);

        // here's the actual curvature change
        let p_tilde_out = [p_tilde_in[0] + q_tilde_in[0] * r1 - q_hat_in[0] * r2, p_tilde_in[1] + q_tilde_in[1] * r1 - q_hat_in[1] * r2];
        let p_hat_out = [p_hat_in[0] + q_tilde_in[0] * r2 + q_hat_in[0] * r3, p_hat_in[1] + q_tilde_in[1] * r2 + q_hat_in[1] * r3];

        // rotate p-q back to e1, e2 system ( RotMat^(-1) = RotMat^T )
        out.p_tilde = [rot[0][0] * p_tilde_out[0] + rot[1][0] * p_hat_out[0], rot[0][0] * p_tilde_out[1] + rot[1][0] * p_hat_out[1]];
        out.p_hat = [rot[0][1] * p_tilde_out[0] + rot[1][1] * p_hat_out[0], rot[0][1] * p_tilde_out[1] + rot[1][1] * p_hat_out[1]];
        out.q_tilde = ray.q_tilde;
        out.q_hat = ray.q_hat;
        out.phi = ray.phi;
    }

    // amplitude and phase change
    let r = reflect_amp(m.atten, m.freq, m.omega, hs, refc, tg, th, c, rho, ray.amp, ray.phase)?;
    out.amp = r.amp;
    out.phase = r.phase;
    Ok(out)
}

/// Normal and curvatures of a boundary at the reflection point `x`: interpolated node
/// normals for the curvilinear option, the triangle normal otherwise.
#[inline]
fn bdry_at(b: &Bdry3D, s: &SegState, x: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    if b.kind[0] == b'C' {
        let s1 = (x[0] - s.x[0]) / s.deltax; // proportional distance along segment
        let s2 = (x[1] - s.x[1]) / s.deltay;
        let p00 = b.at(s.ix, s.iy);
        let p10 = b.at(s.ix + 1, s.iy);
        let p11 = b.at(s.ix + 1, s.iy + 1);
        let p01 = b.at(s.ix, s.iy + 1);
        let mut n = [0.0; 3];
        for k in 0..3 {
            n[k] = p00.noden[k] * (1.0 - s1) * (1.0 - s2) + p10.noden[k] * s1 * (1.0 - s2) + p11.noden[k] * s1 * s2 + p01.noden[k] * (1.0 - s1) * s2;
        }
        (n, [p00.z_xx, p00.z_xy, p00.z_yy], [p00.kappa_xx, p00.kappa_xy, p00.kappa_yy])
    } else {
        (s.n, [0.0; 3], [0.0; 3]) // normal is constant in a segment
    }
}

#[inline(always)]
fn distances3d(x: [f64; 3], st: &State3) -> (f64, f64) {
    let d_top = [x[0] - st.top.x[0], x[1] - st.top.x[1], x[2] - st.top.x[2]];
    let d_bot = [x[0] - st.bot.x[0], x[1] - st.bot.x[1], x[2] - st.bot.x[2]];
    (-dot3(st.top.n, d_top), -dot3(st.bot.n, d_bot))
}

/// Has the ray left the beam box or the region covered by the boundaries?
#[inline(always)]
fn outside(m: &Model3D, xs: [f64; 3], x: [f64; 3]) -> bool {
    (x[0] - xs[0]).abs() > m.bx.x
        || (x[1] - xs[1]).abs() > m.bx.y
        || x[2].abs() > m.bx.z
        || x[0] < m.xlim[0]
        || x[1] < m.ylim[0]
        || x[0] > m.xlim[1]
        || x[1] > m.ylim[1]
}

/// `TraceRay3D`: traces the beam with take-off angles `alpha`, `beta` (radians) from `xs`.
pub fn trace_ray3d(m: &Model3D, xs: [f64; 3], alpha: f64, beta: f64, amp0: f64, ray: &mut Vec<Ray3DPt>) -> Result<()> {
    let mut st = State3::new(m);
    ray.clear();

    let s = m.ssp.eval3(xs, &mut st.seg);
    let c = s.c;
    ray.push(Ray3DPt {
        x: xs,
        t: [alpha.cos() * beta.cos() / c, alpha.cos() * beta.sin() / c, alpha.sin() / c],
        c,
        phi: 0.0,
        tau: C64::new(0.0, 0.0),
        amp: amp0,
        phase: 0.0,
        num_top_bnc: 0,
        num_bot_bnc: 0,
        p_tilde: [1.0, 0.0],
        q_tilde: [0.0, 0.0],
        p_hat: [0.0, 1.0],
        q_hat: [0.0, 0.0],
        det_q: 0.0,
    });

    st.locate(m, xs)?; // identify the top and bottom segments above / below the source
    let (mut dist_beg_top, mut dist_beg_bot) = distances3d(xs, &st);
    if dist_beg_top <= 0.0 || dist_beg_bot <= 0.0 {
        return Ok(()); // source must be within the medium
    }

    loop {
        let r1 = step3d(m, &mut st, xs, &ray[ray.len() - 1]);
        if st.seg.outside {
            return Err(BhError::fatal("sspMod: Hexahedral", "ray is outside the box where the soundspeed is defined"));
        }
        if !st.locate(m, r1.x)? {
            break; // we escaped the box ( the new point is not kept )
        }
        ray.push(r1);
        st.province(m);

        // Reflections?
        // Tests that ray at step is is inside, and ray at step is+1 is outside
        // to detect only a crossing from inside to outside
        let (mut dist_end_top, mut dist_end_bot) = distances3d(r1.x, &st);

        if dist_beg_top > 0.0 && dist_end_top <= 0.0 {
            let (n_int, z, _) = bdry_at(&m.top, &st.top, r1.x);
            let mut hs = st.top_hs;
            let mut r2 = reflect3d(m, &mut st.seg, &r1, &mut hs, n_int, z, m.r_top)?;
            st.top_hs = hs;
            r2.num_top_bnc = r1.num_top_bnc + 1;
            ray.push(r2);
            let d = distances3d(r2.x, &st);
            dist_end_top = d.0;
            dist_end_bot = d.1;
        } else if dist_beg_bot > 0.0 && dist_end_bot <= 0.0 {
            let (n_int, z, _) = bdry_at(&m.bot, &st.bot, r1.x);
            let mut hs = st.bot_hs;
            let mut r2 = reflect3d(m, &mut st.seg, &r1, &mut hs, n_int, z, m.r_bot)?;
            st.bot_hs = hs;
            r2.num_bot_bnc = r1.num_bot_bnc + 1;
            ray.push(r2);
            let d = distances3d(r2.x, &st);
            dist_end_top = d.0;
            dist_end_bot = d.1;
        }

        // Has the ray exited the beam box, lost its energy, escaped the boundaries, or exceeded the storage limit?
        let last = &ray[ray.len() - 1];
        if outside(m, xs, last.x) || last.amp < 0.005_f32 as f64 || st.small > 500_000 {
            break;
        } else if ray.len() - 1 >= MAX_N - 3 {
            ray.pop(); // insufficient storage for ray trajectory
            break;
        }

        dist_beg_top = dist_end_top;
        dist_beg_bot = dist_end_bot;
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------
// Nx2D: 2D rays in the vertical plane of a bearing line through the 3D environment
// ---------------------------------------------------------------------------------------

#[inline(always)]
fn to3d(xs: [f64; 3], tradial: [f64; 2], x: [f64; 2]) -> [f64; 3] {
    [xs[0] + x[0] * tradial[0], xs[1] + x[0] * tradial[1], x[1]]
}

/// `Step2D` of BELLHOP3D: a single step of a 2D ray in the radial plane `tradial`.
pub fn step2d_nx(m: &Model3D, st: &mut State3, xs: [f64; 3], tradial: [f64; 2], ray0: &Ray2DPt) -> Ray2DPt {
    let ssp = m.ssp;

    // *** Phase 1 (an Euler step)
    let s0 = if ray0.x == st.last2.0 { st.last2.1 } else { ssp.eval2_radial(ray0.x, xs, tradial, &mut st.seg) };
    let (c0, gradc0) = (s0.c, s0.gradc);
    let csq0 = c0 * c0;
    let cnn0_csq0 = s0.crr * (ray0.t[1] * ray0.t[1]) - 2.0 * s0.crz * ray0.t[0] * ray0.t[1] + s0.czz * (ray0.t[0] * ray0.t[0]);
    let urayt0 = [c0 * ray0.t[0], c0 * ray0.t[1]]; // unit tangent to ray

    let iseg0 = (st.seg.x, st.seg.y, st.seg.z); // make note of current layer

    let rayx3d = to3d(xs, tradial, ray0.x);
    let rayt3d = [urayt0[0] * tradial[0], urayt0[0] * tradial[1], urayt0[1]];
    let h = reduce_step3d(m, st, xs, rayx3d, rayt3d, iseg0, m.deltas);
    let halfh = 0.5 * h; // first step of the modified polygon method is a half step

    let ray1_x = [ray0.x[0] + halfh * urayt0[0], ray0.x[1] + halfh * urayt0[1]];
    // ( a zero gradient component leaves the tangent component untouched: skip the division )
    let ray1_t = [
        if gradc0[0] != 0.0 { ray0.t[0] - halfh * gradc0[0] / csq0 } else { ray0.t[0] },
        ray0.t[1] - halfh * gradc0[1] / csq0,
    ];
    let ray1_p = [ray0.p[0] - halfh * cnn0_csq0 * ray0.q[0], ray0.p[1] - halfh * cnn0_csq0 * ray0.q[1]];
    let ray1_q = [ray0.q[0] + halfh * c0 * ray0.p[0], ray0.q[1] + halfh * c0 * ray0.p[1]];

    // *** Phase 2
    let s1 = ssp.eval2_radial(ray1_x, xs, tradial, &mut st.seg);
    let (c1, gradc1) = (s1.c, s1.gradc);
    let csq1 = c1 * c1;
    let cnn1_csq1 = s1.crr * (ray1_t[1] * ray1_t[1]) - 2.0 * s1.crz * ray1_t[0] * ray1_t[1] + s1.czz * (ray1_t[0] * ray1_t[0]);
    let urayt1 = [c1 * ray1_t[0], c1 * ray1_t[1]]; // unit tangent to ray

    let rayt3d = [urayt1[0] * tradial[0], urayt1[0] * tradial[1], urayt1[1]];
    let h = reduce_step3d(m, st, xs, rayx3d, rayt3d, iseg0, h);

    // use blend of f' based on proportion of a full step used.
    let w1 = h / (2.0 * halfh);
    let w0 = 1.0 - w1;
    let hw0 = h * w0;
    let hw1 = h * w1;

    let mut ray2 = Ray2DPt {
        x: [ray0.x[0] + hw0 * urayt0[0] + hw1 * urayt1[0], ray0.x[1] + hw0 * urayt0[1] + hw1 * urayt1[1]],
        t: [
            if gradc0[0] != 0.0 || gradc1[0] != 0.0 {
                ray0.t[0] - hw0 * gradc0[0] / csq0 - hw1 * gradc1[0] / csq1
            } else {
                ray0.t[0]
            },
            ray0.t[1] - hw0 * gradc0[1] / csq0 - hw1 * gradc1[1] / csq1,
        ],
        tau: if s0.cimag == 0.0 && s1.cimag == 0.0 {
            C64::new(ray0.tau.re + hw0 / c0 + hw1 / c1, ray0.tau.im + 0.0 + 0.0)
        } else {
            ray0.tau + rdiv(hw0, C64::new(c0, s0.cimag)) + rdiv(hw1, C64::new(c1, s1.cimag))
        },
        p: [
            ray0.p[0] - hw0 * cnn0_csq0 * ray0.q[0] - hw1 * cnn1_csq1 * ray1_q[0],
            ray0.p[1] - hw0 * cnn0_csq0 * ray0.q[1] - hw1 * cnn1_csq1 * ray1_q[1],
        ],
        q: [ray0.q[0] + hw0 * c0 * ray0.p[0] + hw1 * c1 * ray1_p[0], ray0.q[1] + hw0 * c0 * ray0.p[1] + hw1 * c1 * ray1_p[1]],
        amp: ray0.amp,
        phase: ray0.phase,
        num_top_bnc: ray0.num_top_bnc,
        num_bot_bnc: ray0.num_bot_bnc,
        c: 0.0,
    };

    // If we crossed an interface, apply jump condition
    let s2 = ssp.eval2_radial(ray2.x, xs, tradial, &mut st.seg);
    ray2.c = s2.c;
    st.last2 = (ray2.x, s2);

    if (st.seg.x, st.seg.y, st.seg.z) != iseg0 && matches!(ssp.kind, b'N' | b'C' | b'Q' | b'H') {
        let gradcjump = [s2.gradc[0] - gradc0[0], s2.gradc[1] - gradc0[1]]; // precise only for c-linear layers
        let ray2n = [-ray2.t[1], ray2.t[0]]; // ray normal
        let cnjump = dot2(gradcjump, ray2n);
        let csjump = dot2(gradcjump, ray2.t);
        let rm = ray2.t[0] / ray2.t[1];
        let rn = -(rm * (2.0 * cnjump - rm * csjump) / s2.c);
        ray2.p = [ray2.p[0] + ray2.q[0] * rn, ray2.p[1] + ray2.q[1] * rn];
    }
    ray2
}

/// `Reflect2D` of BELLHOP3D: reflect a 2D ray off the trace of a 3D boundary in the radial plane.
#[allow(clippy::too_many_arguments)]
pub fn reflect2d_nx(
    m: &Model3D,
    seg: &mut SspSeg,
    xs: [f64; 3],
    tradial: [f64; 2],
    ray: &Ray2DPt,
    hs: &mut HsRt,
    is_top: bool,
    n_bdry3d: [f64; 3],
    kap: [f64; 3],
    refc: &[ReflCoef],
) -> Result<Ray2DPt> {
    let mut n_bdry = [dot2([n_bdry3d[0], n_bdry3d[1]], tradial), n_bdry3d[2]];

    let mut kappa = kap[0] * (tradial[0] * tradial[0]) + 2.0 * kap[1] * tradial[0] * tradial[1] + kap[2] * (tradial[1] * tradial[1]);
    if is_top {
        kappa = -kappa;
    }

    let th = dot2(ray.t, n_bdry); // component of ray tangent normal to boundary
    let l = norm2(&n_bdry);
    n_bdry = [n_bdry[0] / l, n_bdry[1] / l];
    let mut t_bdry = [ray.t[0] - th * n_bdry[0], ray.t[1] - th * n_bdry[1]]; // component of ray tangent along the boundary
    let l = norm2(&t_bdry);
    t_bdry = [t_bdry[0] / l, t_bdry[1] / l];
    let tg = dot2(ray.t, t_bdry); // component of ray tangent along the boundary

    let s = m.ssp.eval2_radial(ray.x, xs, tradial, seg); // just to get c
    let (c, gradc, rho) = (s.c, s.gradc, s.rho);

    let mut out = Ray2DPt {
        num_top_bnc: ray.num_top_bnc,
        num_bot_bnc: ray.num_bot_bnc,
        x: ray.x,
        t: [ray.t[0] - 2.0 * th * n_bdry[0], ray.t[1] - 2.0 * th * n_bdry[1]], // changing the ray direction
        tau: ray.tau,
        c,
        ..Default::default()
    };

    // *** CurvatureCorrection2: change in curvature (Muller, Geoph. J. R.A.S., 79 (1984))
    {
        let urayt = [c * ray.t[0], c * ray.t[1]]; // incident unit ray tangent and normal
        let urayn = [-urayt[1], urayt[0]];
        // reflected unit ray tangent and normal (the reflected system has a different orientation)
        let urayt_out = [c * out.t[0], c * out.t[1]];
        let urayn_out = [urayt_out[1], -urayt_out[0]];

        let mut rn = 2.0 * kappa / (c * c) / th; // boundary curvature correction

        let mut cnjump = -dot2(gradc, [urayn_out[0] - urayn[0], urayn_out[1] - urayn[1]]);
        let csjump = -dot2(gradc, [urayt_out[0] - urayt[0], urayt_out[1] - urayt[1]]);

        if is_top {
            cnjump = -cnjump; // the (t,n) system of the top boundary has a different sense to the bottom boundary
            rn = -rn;
        }

        let rm = tg / th; // this is tan( alpha ) where alpha is the angle of incidence
        rn += rm * (2.0 * cnjump - rm * csjump) / (c * c);

        match m.beam_kind[2] {
            b'D' => rn *= 2.0,
            b'Z' => rn = 0.0,
            _ => {}
        }

        out.p = [ray.p[0] + ray.q[0] * rn, ray.p[1] + ray.q[1] * rn];
        out.q = ray.q;
    }

    // amplitude and phase change
    let r = reflect_amp(m.atten, m.freq, m.omega, hs, refc, tg, th, c, rho, ray.amp, ray.phase)?;
    out.amp = r.amp;
    out.phase = r.phase;

    if r.half_space_alive && m.beam_kind[3] == b'S' {
        // beam displacement & width change (Seongil's version)
        let ch = rdiv(ray.c, hs.cp.conj());
        let co = ray.t[0] * ray.c;
        let si = ray.t[1] * ray.c;
        let ck = m.omega / ray.c;

        let a = 2.0 * hs.rho * (1.0 - ch * ch);
        let b = co * co - ch * ch;
        let d = hs.rho * hs.rho * si * si + b;
        let sb = csqrt(b);
        let cco = co * co;
        let ssi = si * si;

        let delta = if si != 0.0 { cdiv(a * co / si, ck * sb * d) } else { C64::new(0.0, 0.0) };

        let pdelta = delta.re / (ray.c / co);
        let ddelta = cdiv(-a, ck * sb * d) - cdiv(a * cco / ssi, ck * sb * d) + cdiv(a * cco, ck * b * sb * d)
            - cdiv(a * co / si, ck * sb * d * d) * (2.0 * hs.rho * hs.rho * si * co - 2.0 * co * si);
        let rddelta = -ddelta.re;
        let sddelta = rddelta / rddelta.abs();

        out.x[0] += delta.re; // displacement
        out.tau += pdelta; // phase change
        out.q = [out.q[0] + sddelta * rddelta * si * c * ray.p[0], out.q[1] + sddelta * rddelta * si * c * ray.p[1]]; // beam-width change
    }
    Ok(out)
}

/// `TraceRay2D` of BELLHOP3D: traces a 2D beam along the bearing `beta` (radians).
pub fn trace_ray2d_nx(m: &Model3D, xs: [f64; 3], alpha: f64, beta: f64, amp0: f64, ray: &mut Vec<Ray2DPt>) -> Result<()> {
    let mut st = State3::new(m);
    ray.clear();

    let tradial = [beta.cos(), beta.sin()];
    let x0 = [0.0, xs[2]];
    let s = m.ssp.eval2_radial(x0, xs, tradial, &mut st.seg);
    let c = s.c;
    let mut r0 = Ray2DPt {
        c: 0.0,
        x: x0,
        t: [alpha.cos() / c, alpha.sin() / c],
        p: [1.0, 0.0],
        q: [0.0, 1.0],
        tau: C64::new(0.0, 0.0),
        amp: amp0,
        phase: 0.0,
        num_top_bnc: 0,
        num_bot_bnc: 0,
    };
    // the driver stores the sound speed at the source in the first ray point
    r0.c = c;
    // second component of qv is not used in geometric beam tracing
    if m.run_type[1] == b'G' {
        r0.q = [0.0, 0.0];
    }
    ray.push(r0);

    st.locate(m, xs)?; // identify the top and bottom segments above / below the source
    let (mut dist_beg_top, mut dist_beg_bot) = distances3d(xs, &st);
    if dist_beg_top <= 0.0 || dist_beg_bot <= 0.0 {
        return Ok(()); // source must be within the medium
    }

    loop {
        let r1 = step2d_nx(m, &mut st, xs, tradial, &ray[ray.len() - 1]);
        if st.seg.outside {
            return Err(BhError::fatal("sspMod: Hexahedral", "ray is outside the box where the soundspeed is defined"));
        }
        // convert polar coordinate of ray to x-y coordinate
        let mut x = to3d(xs, tradial, r1.x);
        if !st.locate(m, x)? {
            break; // we escaped the box ( the new point is not kept )
        }
        ray.push(r1);
        st.province(m);

        // Reflections?
        let (mut dist_end_top, mut dist_end_bot) = distances3d(x, &st);

        if dist_beg_top > 0.0 && dist_end_top <= 0.0 {
            let (n_int, _, kap) = bdry_at(&m.top, &st.top, x);
            let mut hs = st.top_hs;
            let mut r2 = reflect2d_nx(m, &mut st.seg, xs, tradial, &r1, &mut hs, true, n_int, kap, m.r_top)?;
            st.top_hs = hs;
            r2.num_top_bnc = r1.num_top_bnc + 1;
            ray.push(r2);
            x = to3d(xs, tradial, r2.x);
            let d = distances3d(x, &st);
            dist_end_top = d.0;
            dist_end_bot = d.1;
        } else if dist_beg_bot > 0.0 && dist_end_bot <= 0.0 {
            let (n_int, _, kap) = bdry_at(&m.bot, &st.bot, x);
            let mut hs = st.bot_hs;
            let mut r2 = reflect2d_nx(m, &mut st.seg, xs, tradial, &r1, &mut hs, false, n_int, kap, m.r_bot)?;
            st.bot_hs = hs;
            r2.num_bot_bnc = r1.num_bot_bnc + 1;
            ray.push(r2);
            x = to3d(xs, tradial, r2.x);
            let d = distances3d(x, &st);
            dist_end_top = d.0;
            dist_end_bot = d.1;
        }

        // Has the ray left the box, lost its energy, escaped the boundaries, or exceeded the storage limit?
        let last = &ray[ray.len() - 1];
        if outside(m, xs, x) || last.amp < 0.005_f32 as f64 || st.small > 50 {
            break;
        } else if ray.len() - 1 >= MAX_N - 3 {
            ray.pop(); // insufficient storage for ray trajectory
            break;
        }

        dist_beg_top = dist_end_top;
        dist_beg_bot = dist_end_bot;
    }
    Ok(())
}
