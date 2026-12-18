//! BELLHOP3D: the full 3D model and the Nx2D model (2D rays along each receiver bearing
//! through a 3D environment).

pub mod bdry3d;
pub mod influence3d;
pub mod ray3d;

use crate::arrivals::{Arrival, ArrivalStore};
use crate::env::{Environment, HalfSpace};
use crate::error::{BhError, Result};
use crate::influence::{
    influence_cerveny_raycen, influence_geo_cart, influence_geo_hat_raycen, influence_sgb, scale_pressure, ArrSink, EigenSink, FieldSink, Sink,
};
use crate::math::{C64, CI, RAD_DEG};
use crate::par;
use crate::ray::{source_amplitude, Ray2DPt};
use crate::results::{Arrivals, Field, Output, RayPath};
use crate::ssp::SspSeg;
use crate::{Backend, RunOptions};
use bdry3d::Bdry3D;
use influence3d::*;
use num_complex::Complex32;
use ray3d::{trace_ray2d_nx, trace_ray3d, Model3D, Ray3DPt};
use std::path::Path;

/// Data that only the 3D model needs: the altimetry and bathymetry grids.
#[derive(Debug, Clone)]
pub struct Env3D {
    pub top: Bdry3D,
    pub bot: Bdry3D,
}

impl Env3D {
    /// `ReadATI3D` and `ReadBTY3D` for the environment at `root`.
    pub(crate) fn read(root: &Path, top: &HalfSpace, bot: &HalfSpace) -> Result<Env3D> {
        let with_ext = |ext: &str| {
            let mut s = root.as_os_str().to_os_string();
            s.push(ext);
            std::path::PathBuf::from(s)
        };
        let t = match top.opt[4] {
            b'~' | b'*' => Bdry3D::from_file(&with_ext(".ati"), true, top.bc)?,
            _ => Bdry3D::flat(top.depth, true),
        };
        let b = match bot.opt[1] {
            b'~' | b'*' => Bdry3D::from_file(&with_ext(".bty"), false, bot.bc)?,
            _ => Bdry3D::flat(bot.depth, false),
        };
        Ok(Env3D { top: t, bot: b })
    }

    /// Flat boundaries at the depths of the half-spaces.
    pub fn flat(top_depth: f64, bot_depth: f64) -> Env3D {
        Env3D { top: Bdry3D::flat(top_depth, true), bot: Bdry3D::flat(bot_depth, false) }
    }
}

/// Maximum length of the ray vector that is written out (`MaxNRayPoints`).
const MAX_N_RAY_POINTS: usize = 500_000;

/// `WriteRay3D`: the points of the first `n` steps that go to the ray file.
fn compress3(m: &Model3D, n: usize, point: impl Fn(usize) -> [f64; 3]) -> Vec<[f64; 3]> {
    let iskip = (n / MAX_N_RAY_POINTS).max(1);
    let mut pts = Vec::with_capacity(n);
    if n == 0 {
        return pts;
    }
    pts.push(point(0));
    for is in 2..=n {
        let x = point(is - 1);
        // ensure that we always write ray points near boundary reflections
        if (m.bot_depth - x[2]).min(x[2] - m.top_depth) < 0.2_f32 as f64 || is % iskip == 0 || is == n {
            pts.push(x);
        }
    }
    pts
}

#[derive(Clone, Copy)]
struct Src {
    isx: usize,
    isy: usize,
    isz: usize,
    xs: [f64; 3],
    /// Sound speed at the source.
    c0: f64,
}

fn ray_path3(m: &Model3D, src: &Src, alpha: f64, beta: f64, ray: &[Ray3DPt], n: usize) -> RayPath {
    let last = &ray[n.max(1) - 1];
    RayPath {
        isz: src.isz,
        isx: src.isx,
        isy: src.isy,
        alpha0: RAD_DEG * alpha,
        beta0: RAD_DEG * beta,
        points: compress3(m, n, |i| ray[i].x),
        is_3d: true,
        num_top_bnc: last.num_top_bnc,
        num_bot_bnc: last.num_bot_bnc,
    }
}

/// An Nx2D ray: the r-z ray is copied to an x-y-z ray along its bearing.
fn ray_path2(m: &Model3D, src: &Src, alpha: f64, beta: f64, ray: &[Ray2DPt], n: usize) -> RayPath {
    let last = &ray[n.max(1) - 1];
    let (sb, cb) = beta.sin_cos();
    RayPath {
        isz: src.isz,
        isx: src.isx,
        isy: src.isy,
        alpha0: RAD_DEG * alpha,
        beta0: RAD_DEG * beta,
        points: compress3(m, n, |i| [src.xs[0] + ray[i].x[0] * cb, src.xs[1] + ray[i].x[0] * sb, ray[i].x[1]]),
        is_3d: true,
        num_top_bnc: last.num_top_bnc,
        num_bot_bnc: last.num_bot_bnc,
    }
}

/// `PickEpsilon` of BELLHOP3D (first component), used by the paraxial beams of Nx2D runs.
fn pick_epsilon3(m: &Model3D, c: f64) -> Result<C64> {
    let kind = &m.beam_kind;
    let mut eps_opt = C64::new(0.0, 0.0);
    match kind[0] {
        b'C' | b'R' => match kind[1] {
            b'F' => {
                let half_width = 2.0 / ((m.omega / c) * m.dalpha);
                eps_opt = CI * 0.5 * m.omega * half_width * half_width;
            }
            b'M' => {
                let half_width = (2.0 * c * 1000.0 * m.env.beam.r_loop / m.omega).sqrt();
                eps_opt = CI * 0.5 * m.omega * half_width * half_width;
            }
            b'C' => {}
            _ => return Err(BhError::fatal("BELLHOP3D: PickEpsilon", "Invalid BeamType( 2 : 2 )")),
        },
        b'g' | b'G' | b'^' | b'b' | b'B' => {}
        b'S' => {
            let half_width = 2.0 / ((m.omega / c) * m.dalpha);
            eps_opt = CI * 0.5 * m.omega * half_width * half_width;
        }
        _ => return Err(BhError::fatal("PickEpsilon", "Unknown beam type (second letter of run type)")),
    }
    Ok(m.env.beam.eps_multiplier * eps_opt)
}

/// Traces beam ( `alpha`, `beta` ) in 3D and applies its influence to `sink`.
fn beam3<S: Sink3>(m: &Model3D, src: &Src, alpha: f64, beta: f64, ray: &mut Vec<Ray3DPt>, sink: &mut S) -> Result<()> {
    let amp0 = source_amplitude(&m.m2, alpha, src.c0, [0.0, src.xs[2]]);
    trace_ray3d(m, src.xs, alpha, beta, amp0, ray)?;
    match m.run_type[1] {
        b'g' => influence3d_geo_raycen(m, src.xs, ray, alpha, false, sink),
        b'b' => influence3d_geo_raycen(m, src.xs, ray, alpha, true, sink),
        b'B' => influence3d_geo_cart(m, src.xs, ray, alpha, true, sink),
        b'G' | b'^' | b' ' => influence3d_geo_cart(m, src.xs, ray, alpha, false, sink),
        b'C' => return Err(BhError::fatal("BELLHOP3D", "Run Type 'C' not supported at this time")),
        _ => return Err(BhError::fatal("BELLHOP3D", "Invalid Run Type")),
    }
    Ok(())
}

/// Traces the Nx2D beam ( `alpha`, `beta` ) and applies its influence to `sink`.
fn beam2<S: Sink>(m: &Model3D, src: &Src, eps: C64, alpha: f64, beta: f64, ray: &mut Vec<Ray2DPt>, sink: &mut S) -> Result<()> {
    let m2 = &m.m2;
    let amp0 = source_amplitude(m2, alpha, src.c0, [0.0, src.xs[2]]);
    trace_ray2d_nx(m, src.xs, alpha, beta, amp0, ray)?;
    match m.beam_kind[0] {
        b'R' => {
            let i_beam_window2 = m.env.beam.i_beam_window * m.env.beam.i_beam_window;
            let radius_max = 50.0 * src.c0 / m.freq; // 50 wavelength max radius
            influence_cerveny_raycen(m2, ray, eps, alpha, i_beam_window2, radius_max, sink)
        }
        b'C' => return Err(BhError::fatal("BELLHOP3D", "Run Type 'C' not supported at this time")),
        b'g' => influence_geo_hat_raycen(m2, ray, alpha, sink),
        b'S' => influence_sgb(m2, ray, alpha, sink),
        b'B' => influence_geo_cart(m2, ray, alpha, true, sink),
        b'G' | b'^' | b' ' => influence_geo_cart(m2, ray, alpha, false, sink),
        _ => return Err(BhError::fatal("BELLHOP3D", "Invalid Run Type")),
    }
    Ok(())
}

fn first_error<T>(v: Vec<Result<T>>) -> Result<Vec<T>> {
    let mut out = Vec::with_capacity(v.len());
    for r in v {
        out.push(r?);
    }
    Ok(out)
}

/// Runs the 3D model.
pub fn run3d(env: &Environment, opts: &RunOptions) -> Result<Output> {
    if opts.backend == Backend::Gpu {
        return Err(BhError::Gpu("the GPU backend handles the 2D model only; use Backend::Auto or Backend::Cpu for BELLHOP3D runs".into()));
    }
    let m = Model3D::new(env)?;
    par::with_threads(opts.threads, || run3d_inner(&m))
}

/// Per-worker accumulator of a field calculation.
struct Acc<R> {
    p: Vec<C64>,
    ray: Vec<R>,
    err: Option<BhError>,
}

fn merge<R>(parts: Vec<Acc<R>>, n: usize) -> Result<Vec<C64>> {
    let mut total: Option<Vec<C64>> = None;
    for p in parts {
        if let Some(e) = p.err {
            return Err(e);
        }
        match total.as_mut() {
            None => total = Some(p.p),
            Some(t) => {
                for (a, b) in t.iter_mut().zip(p.p.iter()) {
                    *a += b;
                }
            }
        }
    }
    Ok(total.unwrap_or_else(|| vec![C64::new(0.0, 0.0); n]))
}

fn run3d_inner(m: &Model3D) -> Result<Output> {
    let env = m.env;
    let rt = m.run_type;
    let pos = &env.pos;
    let (nsx, nsy, nsz) = (pos.sx.len(), pos.sy.len(), pos.sz.len());
    let ntheta = pos.theta.len();
    let nz = m.rz.len();
    let nrr = m.rr.len();
    let per_src = ntheta * nz * nrr;
    let nx2d = rt[5] == b'2';
    let omega = m.omega;

    // the beams, in the order BELLHOP3D traces them: bearing by bearing
    let (sa, sb) = (env.angles.i_single_alpha, env.angles.i_single_beta);
    let mut beams: Vec<(usize, usize)> = Vec::new();
    for ibeta in 0..m.beta.len() {
        if sb == 0 || ibeta + 1 == sb {
            for ialpha in 0..m.alpha.len() {
                if sa == 0 || ialpha + 1 == sa {
                    beams.push((ibeta, ialpha));
                }
            }
        }
    }
    let nb = beams.len();

    if nx2d && m.beam_kind[0] == b'R' && rt[0] != b'R' && m.delta_r == 0.0 {
        return Err(BhError::fatal("InfluenceCerveny", "Number of ranges must be > 1"));
    }

    let mut rays: Vec<RayPath> = Vec::new();
    let mut pressure = Vec::new();
    let mut arrivals: Vec<Vec<Arrival>> = Vec::new();
    match rt[0] {
        b'C' | b'S' | b'I' => pressure = vec![Complex32::new(0.0, 0.0); nsx * nsy * nsz * per_src],
        b'A' | b'a' => arrivals = vec![Vec::new(); nsx * nsy * nsz * per_src],
        b'R' | b'E' => {}
        _ => return Err(BhError::fatal("ReadRunType", "Unknown RunType selected")),
    }
    const ARRIVALS_STORAGE: usize = 4_000_000;
    let max_n_arr = (ARRIVALS_STORAGE / per_src.max(1)).max(10);
    let coherent = rt[0] == b'C';
    let gaussian = matches!(m.beam_kind[0], b'B' | b'b');

    for isz in 0..nsz {
        for isx in 0..nsx {
            for isy in 0..nsy {
                let xs = [pos.sx[isx], pos.sy[isy], pos.sz[isz] as f64];
                let mut seg = SspSeg::default();
                let c0 = m.ssp.eval3(xs, &mut seg).c;
                let src = Src { isx, isy, isz, xs, c0 };
                let isrc = (isx * nsy + isy) * nsz + isz;
                let eps = if nx2d && rt[0] != b'R' { pick_epsilon3(m, c0)? } else { C64::new(0.0, 0.0) };

                match rt[0] {
                    b'R' => {
                        // ray trace
                        let res = if nx2d {
                            par::map_indices(nb, Vec::<Ray2DPt>::new, |ray, k| -> Result<RayPath> {
                                let (alpha, beta) = (m.alpha[beams[k].1], m.beta[beams[k].0]);
                                let amp0 = source_amplitude(&m.m2, alpha, c0, [0.0, xs[2]]);
                                trace_ray2d_nx(m, xs, alpha, beta, amp0, ray)?;
                                Ok(ray_path2(m, &src, alpha, beta, ray, ray.len()))
                            })
                        } else {
                            par::map_indices(nb, Vec::<Ray3DPt>::new, |ray, k| -> Result<RayPath> {
                                let (alpha, beta) = (m.alpha[beams[k].1], m.beta[beams[k].0]);
                                let amp0 = source_amplitude(&m.m2, alpha, c0, [0.0, xs[2]]);
                                trace_ray3d(m, xs, alpha, beta, amp0, ray)?;
                                Ok(ray_path3(m, &src, alpha, beta, ray, ray.len()))
                            })
                        };
                        rays.extend(first_error(res)?);
                    }
                    b'E' => {
                        // eigenrays
                        let res = if nx2d {
                            par::map_indices(nb, Vec::<Ray2DPt>::new, |ray, k| -> Result<Vec<RayPath>> {
                                let (alpha, beta) = (m.alpha[beams[k].1], m.beta[beams[k].0]);
                                let mut sink = EigenSink::default();
                                beam2(m, &src, eps, alpha, beta, ray, &mut sink)?;
                                Ok(sink.hits.iter().map(|&is| ray_path2(m, &src, alpha, beta, ray, is)).collect())
                            })
                        } else {
                            par::map_indices(nb, Vec::<Ray3DPt>::new, |ray, k| -> Result<Vec<RayPath>> {
                                let (alpha, beta) = (m.alpha[beams[k].1], m.beta[beams[k].0]);
                                let mut sink = EigenSink3::default();
                                beam3(m, &src, alpha, beta, ray, &mut sink)?;
                                Ok(sink.hits.iter().map(|&is| ray_path3(m, &src, alpha, beta, ray, is)).collect())
                            })
                        };
                        for v in first_error(res)? {
                            rays.extend(v);
                        }
                    }
                    b'A' | b'a' => {
                        let out = &mut arrivals[isrc * per_src..(isrc + 1) * per_src];
                        if nx2d {
                            // every radial has its own 2D arrival lists; the radials are independent
                            let radials: Vec<usize> = (0..m.beta.len()).filter(|&ib| sb == 0 || ib + 1 == sb).collect();
                            let res = par::map_indices(radials.len(), Vec::<Ray2DPt>::new, |ray, k| -> Result<ArrivalStore> {
                                let ibeta = radials[k];
                                let beta = m.beta[ibeta];
                                let mut store = ArrivalStore::new(nz * nrr, max_n_arr);
                                for ialpha in 0..m.alpha.len() {
                                    if !(sa == 0 || ialpha + 1 == sa) {
                                        continue;
                                    }
                                    let alpha = m.alpha[ialpha];
                                    let mut sink = ArrSink::default();
                                    beam2(m, &src, eps, alpha, beta, ray, &mut sink)?;
                                    for a in &sink.list {
                                        store.add(
                                            a.iz as usize * nrr + a.ir as usize,
                                            omega,
                                            a.amp,
                                            a.phase,
                                            a.delay,
                                            RAD_DEG * alpha,
                                            0.0,
                                            a.rcvr_decl_angle,
                                            0.0,
                                            a.num_top_bnc,
                                            a.num_bot_bnc,
                                        );
                                    }
                                }
                                Ok(store)
                            });
                            for (k, store) in first_error(res)?.into_iter().enumerate() {
                                let ibeta = radials[k];
                                let azim = (RAD_DEG * m.beta[ibeta]) as f32; // rcvr angle is same as source angle
                                let lists = store.scaled(|idx| {
                                    let r = m.rr[idx % nrr];
                                    if r == 0.0 {
                                        1.0e5_f32 as f64 // avoid /0 at origin
                                    } else {
                                        1.0 / r.sqrt() // cyl. spreading
                                    }
                                });
                                for (idx, mut list) in lists.into_iter().enumerate() {
                                    for a in list.iter_mut() {
                                        a.src_azim_angle = azim;
                                        a.rcvr_azim_angle = azim;
                                    }
                                    out[ibeta * nz * nrr + idx] = list;
                                }
                            }
                        } else {
                            let mut store = ArrivalStore::new(per_src, max_n_arr);
                            // Beams are traced in parallel, a batch at a time, and their arrivals are then
                            // merged in beam order, because AddArr3D depends on the order of the beams.
                            let batch = (par::num_threads() * 8).max(1);
                            let mut k0 = 0;
                            while k0 < nb {
                                let k1 = (k0 + batch).min(nb);
                                let res = par::map_indices(k1 - k0, Vec::<Ray3DPt>::new, |ray, k| -> Result<ArrSink3> {
                                    let (alpha, beta) = (m.alpha[beams[k0 + k].1], m.beta[beams[k0 + k].0]);
                                    let mut sink = ArrSink3 { nz, nr: nrr, list: Vec::new() };
                                    beam3(m, &src, alpha, beta, ray, &mut sink)?;
                                    Ok(sink)
                                });
                                for (k, sink) in first_error(res)?.into_iter().enumerate() {
                                    let (alpha, beta) = (m.alpha[beams[k0 + k].1], m.beta[beams[k0 + k].0]);
                                    for a in &sink.list {
                                        store.add(
                                            a.idx as usize,
                                            omega,
                                            a.amp,
                                            a.phase,
                                            a.delay,
                                            RAD_DEG * alpha,
                                            RAD_DEG * beta,
                                            a.rcvr_decl_angle,
                                            a.rcvr_azim_angle,
                                            a.num_top_bnc,
                                            a.num_bot_bnc,
                                        );
                                    }
                                }
                                k0 = k1;
                            }
                            for (idx, list) in store.scaled(|_| 1.0).into_iter().enumerate() {
                                out[idx] = list;
                            }
                        }
                    }
                    _ => {
                        // TL calculation
                        let zero = C64::new(0.0, 0.0);
                        let mut p = if nx2d {
                            // p[ itheta ][ iz + nz * ir ]: one 2D field per radial
                            let slab = nz * nrr;
                            let parts = par::fold_indices(
                                nb,
                                || Acc { p: vec![zero; per_src], ray: Vec::<Ray2DPt>::new(), err: None },
                                |acc, k| {
                                    if acc.err.is_some() {
                                        return;
                                    }
                                    let (ibeta, ialpha) = beams[k];
                                    let mut sink = FieldSink { u: &mut acc.p[ibeta * slab..(ibeta + 1) * slab], nz, omega, coherent, gaussian };
                                    if let Err(e) = beam2(m, &src, eps, m.alpha[ialpha], m.beta[ibeta], &mut acc.ray, &mut sink) {
                                        acc.err = Some(e);
                                    }
                                },
                            );
                            let mut u = merge(parts, per_src)?;
                            // scale the pressure and copy each 2D slice into the radial of the 3D field
                            let mut p = vec![zero; per_src];
                            for itheta in 0..ntheta {
                                let s = &mut u[itheta * slab..(itheta + 1) * slab];
                                scale_pressure(m.dalpha, c0, m.rr, s, nz, &rt, m.freq);
                                for iz in 0..nz {
                                    for ir in 0..nrr {
                                        p[(itheta * nz + iz) * nrr + ir] = s[iz + nz * ir];
                                    }
                                }
                            }
                            p
                        } else {
                            let parts = par::fold_indices(
                                nb,
                                || Acc { p: vec![zero; per_src], ray: Vec::<Ray3DPt>::new(), err: None },
                                |acc, k| {
                                    if acc.err.is_some() {
                                        return;
                                    }
                                    let (ibeta, ialpha) = beams[k];
                                    let mut sink = FieldSink3 { p: &mut acc.p, nz, nr: nrr, omega, coherent, gaussian };
                                    if let Err(e) = beam3(m, &src, m.alpha[ialpha], m.beta[ibeta], &mut acc.ray, &mut sink) {
                                        acc.err = Some(e);
                                    }
                                },
                            );
                            let mut p = merge(parts, per_src)?;
                            scale_pressure3d(&mut p, coherent);
                            p
                        };
                        for (o, v) in pressure[isrc * per_src..(isrc + 1) * per_src].iter_mut().zip(p.drain(..)) {
                            *o = Complex32::new(v.re as f32, v.im as f32);
                        }
                    }
                }
            }
        }
    }

    Ok(match rt[0] {
        b'R' => Output::Rays(rays),
        b'E' => Output::Eigenrays(rays),
        b'A' | b'a' => Output::Arrivals(Arrivals { n_sx: nsx, n_sy: nsy, n_sz: nsz, n_theta: ntheta, n_rz: nz, n_rr: nrr, arr: arrivals }),
        _ => Output::Field(Field { n_sx: nsx, n_sy: nsy, n_sz: nsz, n_theta: ntheta, n_rz: nz, n_rr: nrr, pressure }),
    })
}
