//! Tracing a single 2D beam: the step (`Step2D`), boundary reflection (`Reflect2D`) and the
//! driver (`TraceRay2D`).

use crate::atten::AttenParams;
use crate::boundary::Boundary;
use crate::env::{BeamBox, Environment, HalfSpace};
use crate::error::{BhError, Result};
use crate::math::{cdiv, csqrt, dot2, rdiv, C64, CI, DEG_RAD, PI, RAD_DEG};
use crate::refcoef::{interpolate_refl_coef, ReflCoef};
use crate::ssp::{Ssp, SspSeg, SspVal2};

/// Maximum number of steps along a ray (`MaxN`).
pub const MAX_N: usize = 2_000_000;

/// One point of a 2D ray (`ray2DPt`).
#[derive(Debug, Clone, Copy, Default)]
pub struct Ray2DPt {
    pub num_top_bnc: i32,
    pub num_bot_bnc: i32,
    /// Ray coordinate ( r, z ).
    pub x: [f64; 2],
    /// Scaled tangent to the ray; `c * t` is the unit tangent.
    pub t: [f64; 2],
    /// Dynamic ray tracing variables.
    pub p: [f64; 2],
    pub q: [f64; 2],
    pub c: f64,
    pub amp: f64,
    pub phase: f64,
    /// Complex travel time (the imaginary part carries volume attenuation).
    pub tau: C64,
}

/// Half-space properties as seen by a ray (they change with range for long-format
/// boundaries and with angle for the grain-size option).
#[derive(Debug, Clone, Copy)]
pub struct HsRt {
    pub bc: u8,
    pub cp: C64,
    pub cs: C64,
    pub rho: f64,
    pub vr: f64,
    pub alpha2_f: f64,
}

impl HsRt {
    pub fn from_hs(hs: &HalfSpace) -> Self {
        HsRt { bc: hs.bc, cp: hs.cp, cs: hs.cs, rho: hs.rho, vr: hs.vr, alpha2_f: hs.alpha2_f }
    }
}

/// Everything a 2D run needs, prepared once (the set-up part of `BellhopCore`).
pub struct Model2D<'a> {
    pub env: &'a Environment,
    pub ssp: &'a Ssp,
    pub atten: &'a AttenParams,
    pub top: Boundary,
    pub bot: Boundary,
    pub r_top: &'a [ReflCoef],
    pub r_bot: &'a [ReflCoef],
    pub freq: f64,
    pub omega: f64,
    pub deltas: f64,
    pub bx: BeamBox,
    /// Take-off angles in radians and their spacing.
    pub alpha: Vec<f64>,
    pub dalpha: f64,
    pub run_type: [u8; 7],
    pub beam_kind: [u8; 4],
    pub top_hs: HsRt,
    pub bot_hs: HsRt,
    pub top_depth: f64,
    pub bot_depth: f64,
    /// Receiver depths (widened from single precision) and ranges.
    pub rz: Vec<f64>,
    pub rr: &'a [f64],
    pub delta_r: f64,
    pub nrz_per_range: usize,
}

impl<'a> Model2D<'a> {
    pub fn new(env: &'a Environment) -> Result<Model2D<'a>> {
        let freq = env.freq;
        let omega = 2.0 * PI * freq;
        let mut deltas = env.beam.deltas;
        if deltas == 0.0 {
            deltas = (env.bot.depth - env.top.depth) / 10.0; // automatic step size selection
        }
        let alpha: Vec<f64> = env.angles.alpha.iter().map(|a| DEG_RAD * a).collect();
        let nalpha = alpha.len();
        if nalpha == 0 {
            return Err(BhError::fatal("BELLHOP", "No beam take-off angles were given"));
        }
        let dalpha = if nalpha != 1 { (alpha[nalpha - 1] - alpha[0]) / (nalpha as f64 - 1.0) } else { 0.0 };
        let run_type = env.beam.run_type;
        if run_type[0] != b'R' && dalpha == 0.0 {
            return Err(BhError::fatal("BELLHOP", "Field calculations need at least two distinct beam angles (Dalpha = 0)"));
        }

        // convert range-dependent geoacoustic parameters from user to program units
        let mut top = env.top_bdry.clone();
        let mut bot = env.bot_bdry.clone();
        for b in [&mut top, &mut bot] {
            if b.kind[1] == b'L' {
                for p in b.pts.iter_mut() {
                    p.hs.cp = env.atten.crci(1.0e20, p.hs.alpha_r, p.hs.alpha_i, freq, freq, env.atten_unit)?;
                    p.hs.cs = env.atten.crci(1.0e20, p.hs.beta_r, p.hs.beta_i, freq, freq, env.atten_unit)?;
                }
            }
        }

        let nrz_per_range = if run_type[4] == b'I' { 1 } else { env.pos.rz.len() };
        if env.pos.rr.is_empty() || env.pos.rz.is_empty() || env.pos.sz.is_empty() {
            return Err(BhError::fatal("BELLHOP", "Source and receiver positions must not be empty"));
        }

        Ok(Model2D {
            env,
            ssp: &env.ssp,
            atten: &env.atten,
            top,
            bot,
            r_top: &env.r_top,
            r_bot: &env.r_bot,
            freq,
            omega,
            deltas,
            bx: env.beam.bx,
            alpha,
            dalpha,
            run_type,
            beam_kind: env.beam.kind,
            top_hs: HsRt::from_hs(&env.top),
            bot_hs: HsRt::from_hs(&env.bot),
            top_depth: env.top.depth,
            bot_depth: env.bot.depth,
            rz: env.pos.rz.iter().map(|&z| z as f64).collect(),
            rr: &env.pos.rr,
            delta_r: env.pos.delta_r,
            nrz_per_range,
        })
    }
}

/// The mutable state that the Fortran code keeps in module variables while tracing a ray.
#[derive(Debug, Clone)]
pub struct RayState {
    pub seg: SspSeg,
    pub iseg_top: usize,
    pub iseg_bot: usize,
    pub r_top_seg: [f64; 2],
    pub r_bot_seg: [f64; 2],
    pub top_hs: HsRt,
    pub bot_hs: HsRt,
    /// The SSP at the end point of the last step, which is where the next step starts.
    pub last_x: [f64; 2],
    pub last_ssp: SspVal2,
}

impl RayState {
    pub fn new(m: &Model2D) -> Self {
        RayState {
            seg: SspSeg::default(),
            iseg_top: 0,
            iseg_bot: 0,
            r_top_seg: [0.0; 2],
            r_bot_seg: [0.0; 2],
            top_hs: m.top_hs,
            bot_hs: m.bot_hs,
            last_x: [f64::NAN; 2],
            last_ssp: SspVal2::default(),
        }
    }

    #[inline]
    fn get_top_seg(&mut self, m: &Model2D, r: f64) -> Result<()> {
        let i = m.top.get_seg(r)?;
        self.iseg_top = i;
        self.r_top_seg = [m.top.pts[i].x[0], m.top.pts[i + 1].x[0]];
        if m.top.kind[1] == b'L' {
            let hs = &m.top.pts[i].hs;
            self.top_hs.cp = hs.cp;
            self.top_hs.cs = hs.cs;
            self.top_hs.rho = hs.rho;
        }
        Ok(())
    }

    #[inline]
    fn get_bot_seg(&mut self, m: &Model2D, r: f64) -> Result<()> {
        let i = m.bot.get_seg(r)?;
        self.iseg_bot = i;
        self.r_bot_seg = [m.bot.pts[i].x[0], m.bot.pts[i + 1].x[0]];
        if m.bot.kind[1] == b'L' {
            let hs = &m.bot.pts[i].hs;
            self.bot_hs.cp = hs.cp;
            self.bot_hs.cs = hs.cs;
            self.bot_hs.rho = hs.rho;
        }
        Ok(())
    }
}

/// `ReduceStep2D`: reduce the step `h` so that it lands on any point where the environment changes.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn reduce_step2d(
    m: &Model2D,
    st: &RayState,
    x0: [f64; 2],
    urayt: [f64; 2],
    isegz0: usize,
    isegr0: usize,
    topx: [f64; 2],
    topn: [f64; 2],
    botx: [f64; 2],
    botn: [f64; 2],
    h: f64,
) -> f64 {
    const EPS: f64 = f64::EPSILON;
    let mut any = false; // set when any crossing below is detected
    let ssp = m.ssp;
    let x = [x0[0] + h * urayt[0], x0[1] + h * urayt[1]]; // make a trial step

    // interface crossing in depth
    let mut h_int = f64::MAX;
    if urayt[1].abs() > EPS {
        if ssp.z[isegz0] > x[1] {
            h_int = (ssp.z[isegz0] - x0[1]) / urayt[1];
            any = true;
        } else if ssp.z[isegz0 + 1] < x[1] {
            h_int = (ssp.z[isegz0 + 1] - x0[1]) / urayt[1];
            any = true;
        }
    }

    // top crossing
    let mut h_top = f64::MAX;
    let d = [x[0] - topx[0], x[1] - topx[1]];
    if dot2(topn, d) > EPS {
        let d0 = [x0[0] - topx[0], x0[1] - topx[1]];
        h_top = -dot2(d0, topn) / dot2(urayt, topn);
        any = true;
    }

    // bottom crossing
    let mut h_bot = f64::MAX;
    let d = [x[0] - botx[0], x[1] - botx[1]];
    if dot2(botn, d) > EPS {
        let d0 = [x0[0] - botx[0], x0[1] - botx[1]];
        h_bot = -dot2(d0, botn) / dot2(urayt, botn);
        any = true;
    }

    // top or bottom segment crossing in range
    // (the limits are only combined when the trial point is outside one of them,
    // which gives the same result as combining them first)
    let qseg = ssp.kind == b'Q';
    let mut h_seg = f64::MAX;
    if urayt[0].abs() > EPS {
        if x[0] < st.r_top_seg[0] || x[0] < st.r_bot_seg[0] || (qseg && x[0] < ssp.seg_r[isegr0]) {
            let mut lo = st.r_top_seg[0].max(st.r_bot_seg[0]);
            if qseg {
                lo = lo.max(ssp.seg_r[isegr0]);
            }
            h_seg = -(x0[0] - lo) / urayt[0];
            any = true;
        } else if x[0] > st.r_top_seg[1] || x[0] > st.r_bot_seg[1] || (qseg && x[0] > ssp.seg_r[isegr0 + 1]) {
            let mut hi = st.r_top_seg[1].min(st.r_bot_seg[1]);
            if qseg {
                hi = hi.min(ssp.seg_r[isegr0 + 1]);
            }
            h_seg = -(x0[0] - hi) / urayt[0];
            any = true;
        }
    }

    // ray mask using a box centered at ( 0, 0 )
    let mut h_boxr = f64::MAX;
    let mut h_boxz = f64::MAX;
    if x[0].abs() > m.bx.r {
        h_boxr = (m.bx.r - x0[0].abs()) / urayt[0].abs();
        any = true;
    }
    if x[1].abs() > m.bx.z {
        h_boxz = (m.bx.z - x0[1].abs()) / urayt[1].abs();
        any = true;
    }

    // (each limit is f64::MAX unless its crossing was detected, so the common case
    // of no crossing at all skips the chain of minimums)
    let mut h = if any {
        h.min(h_int).min(h_top).min(h_bot).min(h_seg).min(h_boxr).min(h_boxz)
    } else {
        h.min(f64::MAX)
    };
    if h < 1.0e-3 * m.deltas {
        h = 1.0e-3 * m.deltas; // make sure we make some motion
    }
    h
}

/// `Step2D`: a single step along the ray with a modified polygon (midpoint) method that
/// allows the step to be cut short at interfaces and boundaries.
#[inline]
pub fn step2d(
    m: &Model2D,
    st: &mut RayState,
    ray0: &Ray2DPt,
    topx: [f64; 2],
    topn: [f64; 2],
    botx: [f64; 2],
    botn: [f64; 2],
) -> Ray2DPt {
    let ssp = m.ssp;

    // *** Phase 1 (an Euler step)
    // The SSP was just evaluated at this very point (end of the previous step, or the
    // reflection), with the segment search in the same state, so the result is reused.
    let s0 = if ray0.x == st.last_x { st.last_ssp } else { ssp.eval2(ray0.x, &mut st.seg) };
    let (c0, gradc0) = (s0.c, s0.gradc);
    let csq0 = c0 * c0;
    let cnn0_csq0 = s0.crr * ray0.t[1] * ray0.t[1] - 2.0 * s0.crz * ray0.t[0] * ray0.t[1] + s0.czz * ray0.t[0] * ray0.t[0];
    let urayt0 = [c0 * ray0.t[0], c0 * ray0.t[1]];

    let isegz0 = st.seg.z; // make note of current layer
    let isegr0 = st.seg.r;

    let h = reduce_step2d(m, st, ray0.x, urayt0, isegz0, isegr0, topx, topn, botx, botn, m.deltas);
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
    let s1 = ssp.eval2(ray1_x, &mut st.seg);
    let (c1, gradc1) = (s1.c, s1.gradc);
    let csq1 = c1 * c1;
    let cnn1_csq1 = s1.crr * ray1_t[1] * ray1_t[1] - 2.0 * s1.crz * ray1_t[0] * ray1_t[1] + s1.czz * ray1_t[0] * ray1_t[0];
    let urayt1 = [c1 * ray1_t[0], c1 * ray1_t[1]];

    let h = reduce_step2d(m, st, ray0.x, urayt1, isegz0, isegr0, topx, topn, botx, botn, h);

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
    let s2 = ssp.eval2(ray2.x, &mut st.seg);
    ray2.c = s2.c;
    st.last_x = ray2.x;
    st.last_ssp = s2;

    if st.seg.z != isegz0 || st.seg.r != isegr0 {
        match ssp.kind {
            b'N' | b'C' | b'Q' | b'H' => {
                let gradcjump = [s2.gradc[0] - gradc0[0], s2.gradc[1] - gradc0[1]]; // precise only for c-linear layers
                let ray2n = [-ray2.t[1], ray2.t[0]]; // ray normal
                let cnjump = dot2(gradcjump, ray2n);
                let csjump = dot2(gradcjump, ray2.t);
                let rm = if st.seg.z != isegz0 {
                    ray2.t[0] / ray2.t[1] // crossing in depth
                } else {
                    -ray2.t[1] / ray2.t[0] // crossing in range
                };
                let rn = rm * (2.0 * cnjump - rm * csjump) / s2.c;
                ray2.p = [ray2.p[0] - ray2.q[0] * rn, ray2.p[1] - ray2.q[1] * rn];
            }
            _ => {}
        }
    }
    ray2
}

/// `Reflect2D`: reflect the ray point `ray` off a boundary with tangent `t_bdry`, normal
/// `n_bdry` and curvature `kappa`. Returns the reflected ray point.
#[allow(clippy::too_many_arguments)]
pub fn reflect2d(
    m: &Model2D,
    seg: &mut SspSeg,
    ray: &Ray2DPt,
    hs: &mut HsRt,
    is_top: bool,
    t_bdry: [f64; 2],
    n_bdry: [f64; 2],
    kappa: f64,
    refc: &[ReflCoef],
) -> Result<Ray2DPt> {
    let omega = m.omega;
    let tg = dot2(ray.t, t_bdry); // component of ray tangent along the boundary
    let th = dot2(ray.t, n_bdry); // component of ray tangent normal to boundary

    let s = m.ssp.eval2(ray.x, seg); // just to get c (and the gradient for the curvature change)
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
    match hs.bc {
        b'R' => {
            out.amp = ray.amp;
            out.phase = ray.phase;
        }
        b'V' => {
            out.amp = ray.amp;
            out.phase = ray.phase + PI;
        }
        b'F' => {
            let mut theta = RAD_DEG * th.atan2(tg).abs(); // angle of incidence (relative to normal to bathymetry)
            if theta > 90.0 {
                theta = 180.0 - theta; // reflection coefficient is symmetric about 90 degrees
            }
            let (r, phi) = interpolate_refl_coef(theta, refc);
            out.amp = ray.amp * r;
            out.phase = ray.phase + phi;
        }
        b'A' | b'G' => {
            let kx = C64::new(omega * tg, 0.0); // wavenumber in direction parallel to bathymetry
            let kz = C64::new(omega * th, 0.0); // wavenumber in direction perpendicular to bathymetry (in ocean)

            if hs.bc == b'G' {
                // grain-size option: sound speed in sediment from the speed ratio
                let alpha_r = hs.vr * c;
                let alpha_i = hs.alpha2_f * (hs.vr * c / 1000.0) * 10f64.ln() / (40.0 * PI); // loss parameter
                hs.cp = m.atten.crci(0.0, alpha_r, alpha_i, m.freq, m.freq, *b"L ")?;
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
                out.amp = 0.0;
                out.phase = ray.phase;
            } else {
                out.amp = refl.norm() * ray.amp;
                out.phase = ray.phase + refl.im.atan2(refl.re);

                if m.beam_kind[3] == b'S' {
                    // beam displacement & width change (Seongil's version)
                    let ch = rdiv(ray.c, hs.cp.conj());
                    let co = ray.t[0] * ray.c;
                    let si = ray.t[1] * ray.c;
                    let ck = omega / ray.c;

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

                    // update by Diana McCammon to allow a sloping bottom
                    let theta_bot = (t_bdry[1] / t_bdry[0]).atan(); // bottom angle
                    out.x[0] += delta.re * theta_bot.cos(); // range displacement
                    out.x[1] += delta.re * theta_bot.sin(); // depth displacement
                    out.tau += pdelta; // phase change
                    out.q = [out.q[0] + sddelta * rddelta * si * c * ray.p[0], out.q[1] + sddelta * rddelta * si * c * ray.p[1]];
                }
            }
        }
        _ => {
            return Err(BhError::fatal("Reflect2D", "Unknown boundary condition type"));
        }
    }
    Ok(out)
}

/// `Distances2D`: (normal) distances from the ray point to the top and bottom boundaries.
#[inline(always)]
fn distances2d(rayx: [f64; 2], topx: [f64; 2], botx: [f64; 2], topn: [f64; 2], botn: [f64; 2]) -> ([f64; 2], [f64; 2], f64, f64) {
    let d_top = [rayx[0] - topx[0], rayx[1] - topx[1]];
    let d_bot = [rayx[0] - botx[0], rayx[1] - botx[1]];
    (d_top, d_bot, -dot2(topn, d_top), -dot2(botn, d_bot))
}

/// `TraceRay2D`: traces the beam with take-off angle `alpha` (radians) from the source `xs`.
/// The points are left in `ray`; any previous content is discarded.
pub fn trace_ray2d(m: &Model2D, xs: [f64; 2], alpha: f64, amp0: f64, ray: &mut Vec<Ray2DPt>) -> Result<SspSeg> {
    let mut st = RayState::new(m);
    ray.clear();

    // Initial conditions
    let s = m.ssp.eval2(xs, &mut st.seg);
    let c = s.c;
    let mut r0 = Ray2DPt {
        c,
        x: xs,
        t: [alpha.cos() / c, alpha.sin() / c],
        p: [1.0, 0.0],
        q: [0.0, 1.0],
        tau: C64::new(0.0, 0.0),
        amp: amp0,
        phase: 0.0,
        num_top_bnc: 0,
        num_bot_bnc: 0,
    };
    // second component of qv is not used in geometric beam tracing
    if m.run_type[1] == b'G' {
        r0.q = [0.0, 0.0];
    }
    ray.push(r0);

    st.get_top_seg(m, xs[0])?; // identify the top segment above the source
    st.get_bot_seg(m, xs[0])?; // identify the bottom segment below the source

    let (_, _, mut dist_beg_top, mut dist_beg_bot) = distances2d(
        r0.x,
        m.top.pts[st.iseg_top].x,
        m.bot.pts[st.iseg_bot].x,
        m.top.pts[st.iseg_top].n,
        m.bot.pts[st.iseg_bot].n,
    );

    if dist_beg_top <= 0.0 || dist_beg_bot <= 0.0 {
        return Ok(st.seg); // source must be within the medium; the ray has a single point
    }

    loop {
        let is = ray.len(); // 1-based index of the current last point
        let top = &m.top.pts[st.iseg_top];
        let bot = &m.bot.pts[st.iseg_bot];
        let r2 = step2d(m, &mut st, &ray[is - 1], top.x, top.n, bot.x, bot.n);
        if st.seg.outside {
            return Err(BhError::fatal("sspMod: Quad", "ray is outside the box where the soundspeed is defined"));
        }
        ray.push(r2);

        // New altimetry segment?
        if r2.x[0] < st.r_top_seg[0] || r2.x[0] > st.r_top_seg[1] {
            st.get_top_seg(m, r2.x[0])?;
        }
        // New bathymetry segment?
        if r2.x[0] < st.r_bot_seg[0] || r2.x[0] > st.r_bot_seg[1] {
            st.get_bot_seg(m, r2.x[0])?;
        }

        // Reflections?
        // Tests that ray at step is is inside, and ray at step is+1 is outside
        // to detect only a crossing from inside to outside
        let top = &m.top.pts[st.iseg_top];
        let bot = &m.bot.pts[st.iseg_bot];
        let (d_end_top, d_end_bot, mut dist_end_top, mut dist_end_bot) = distances2d(r2.x, top.x, bot.x, top.n, bot.n);

        if dist_beg_top > 0.0 && dist_end_top <= 0.0 {
            // top reflection
            let (tn_int, tt_int) = if m.top.kind[0] == b'C' {
                let sss = dot2(d_end_top, top.t) / top.len; // proportional distance along segment
                let nx = &m.top.pts[st.iseg_top + 1];
                (
                    [(1.0 - sss) * top.noden[0] + sss * nx.noden[0], (1.0 - sss) * top.noden[1] + sss * nx.noden[1]],
                    [(1.0 - sss) * top.nodet[0] + sss * nx.nodet[0], (1.0 - sss) * top.nodet[1] + sss * nx.nodet[1]],
                )
            } else {
                (top.n, top.t) // normal is constant in a segment
            };
            let mut hs = st.top_hs;
            let mut r3 = reflect2d(m, &mut st.seg, &r2, &mut hs, true, tt_int, tn_int, top.kappa, m.r_top)?;
            st.top_hs = hs;
            r3.num_top_bnc = r2.num_top_bnc + 1;
            ray.push(r3);
            let d = distances2d(r3.x, top.x, bot.x, top.n, bot.n);
            dist_end_top = d.2;
            dist_end_bot = d.3;
        } else if dist_beg_bot > 0.0 && dist_end_bot <= 0.0 {
            // bottom reflection
            let (bn_int, bt_int) = if m.bot.kind[0] == b'C' {
                let sss = dot2(d_end_bot, bot.t) / bot.len; // proportional distance along segment
                let nx = &m.bot.pts[st.iseg_bot + 1];
                (
                    [(1.0 - sss) * bot.noden[0] + sss * nx.noden[0], (1.0 - sss) * bot.noden[1] + sss * nx.noden[1]],
                    [(1.0 - sss) * bot.nodet[0] + sss * nx.nodet[0], (1.0 - sss) * bot.nodet[1] + sss * nx.nodet[1]],
                )
            } else {
                (bot.n, bot.t)
            };
            let mut hs = st.bot_hs;
            let mut r3 = reflect2d(m, &mut st.seg, &r2, &mut hs, false, bt_int, bn_int, bot.kappa, m.r_bot)?;
            st.bot_hs = hs;
            r3.num_bot_bnc = r2.num_bot_bnc + 1;
            ray.push(r3);
            let d = distances2d(r3.x, top.x, bot.x, top.n, bot.n);
            dist_end_top = d.2;
            dist_end_bot = d.3;
        }

        // Has the ray left the box, lost its energy, escaped the boundaries, or exceeded storage limit?
        let last = &ray[ray.len() - 1];
        if last.x[0].abs() > m.bx.r
            || last.x[1].abs() > m.bx.z
            || last.amp < 0.005_f32 as f64
            || (dist_beg_top < 0.0 && dist_end_top < 0.0)
            || (dist_beg_bot < 0.0 && dist_end_bot < 0.0)
            || last.q[0].abs() > 1.0e100
        {
            break;
        } else if ray.len() - 1 >= MAX_N - 3 {
            ray.pop(); // insufficient storage for ray trajectory
            break;
        }

        dist_beg_top = dist_end_top;
        dist_beg_bot = dist_end_bot;
    }
    Ok(st.seg)
}

/// Source amplitude for take-off angle `alpha` (radians): source beam pattern and, for the
/// semi-coherent option, the Lloyd mirror pattern.
pub fn source_amplitude(m: &Model2D, alpha: f64, c: f64, xs: [f64; 2]) -> f64 {
    let pat = &m.env.src_bm_pat;
    let n = pat.len();
    let src_decl_angle = RAD_DEG * alpha;

    // index of ray angle in beam pattern: MAXLOC( angle, mask = angle < SrcDeclAngle )
    let ang: Vec<f64> = pat.iter().map(|p| p[0]).collect();
    let mut ibp = crate::math::maxloc_less(&ang, src_decl_angle);
    ibp = ibp.max(1).min(n - 1); // don't go before beginning / past end of table
    let (a, b) = (pat[ibp - 1], pat[ibp]);

    // linear interpolation to get amplitude (clamped: no extrapolation outside the table)
    let s = ((src_decl_angle - a[0]) / (b[0] - a[0])).max(0.0).min(1.0);
    let mut amp0 = (1.0 - s) * a[1] + s * b[1];

    // Lloyd mirror pattern for semi-coherent option
    if m.run_type[0] == b'S' {
        amp0 *= (2.0_f32.sqrt() as f64) * (m.omega / c * xs[1] * alpha.sin()).sin().abs();
    }
    amp0
}
