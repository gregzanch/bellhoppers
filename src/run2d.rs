//! The 2D driver (`BellhopCore`): loops over sources and beams and gathers the results.

use crate::arrivals::{arrival_factor_2d, ArrivalStore};
use crate::env::Environment;
use crate::error::{BhError, Result};
use crate::influence::*;
use crate::math::{C64, RAD_DEG};
use crate::par;
use crate::ray::{source_amplitude, trace_ray2d, Model2D, Ray2DPt};
use crate::results::{Arrivals, Field, Output, RayPath};
use crate::ssp::SspSeg;
use crate::{Backend, RunOptions};
use num_complex::Complex32;

/// Maximum length of the ray vector that is written out (`MaxNRayPoints`).
const MAX_N_RAY_POINTS: usize = 500_000;

/// `WriteRay2D`: the points of the first `nsteps1` steps that go to the ray file.
fn compress_ray(m: &Model2D, ray: &[Ray2DPt], nsteps1: usize) -> Vec<[f64; 3]> {
    let iskip = (nsteps1 / MAX_N_RAY_POINTS).max(1);
    let mut pts = Vec::with_capacity(nsteps1);
    if nsteps1 == 0 {
        return pts;
    }
    pts.push([ray[0].x[0], ray[0].x[1], 0.0]);
    for is in 2..=nsteps1 {
        let x = ray[is - 1].x;
        // ensure that we always write ray points near bdry reflections (works only for flat bdry)
        if (m.bot_depth - x[1]).min(x[1] - m.top_depth) < 0.2_f32 as f64 || is % iskip == 0 || is == nsteps1 {
            pts.push([x[0], x[1], 0.0]);
        }
    }
    pts
}

fn ray_path(m: &Model2D, isz: usize, alpha: f64, ray: &[Ray2DPt], nsteps1: usize) -> RayPath {
    let last = &ray[nsteps1.max(1) - 1];
    RayPath {
        isz,
        isx: 0,
        isy: 0,
        alpha0: RAD_DEG * alpha,
        beta0: 0.0,
        points: compress_ray(m, ray, nsteps1),
        is_3d: false,
        num_top_bnc: last.num_top_bnc,
        num_bot_bnc: last.num_bot_bnc,
    }
}

/// Everything about one beam that is fixed by the source.
#[derive(Clone, Copy)]
pub(crate) struct SourceCtx {
    pub xs: [f64; 2],
    /// Sound speed and gradient at the source.
    pub c: f64,
    pub gradc: [f64; 2],
    /// Paraxial beam parameters.
    pub i_beam_window2: i32,
    pub radius_max: f64,
}

/// Traces beam `ialpha` and applies its influence to `sink`.
pub(crate) fn beam_influence<S: Sink>(
    m: &Model2D,
    src: &SourceCtx,
    ialpha: usize,
    ray: &mut Vec<Ray2DPt>,
    sink: &mut S,
) -> Result<()> {
    let alpha = m.alpha[ialpha];
    let amp0 = source_amplitude(m, alpha, src.c, src.xs);
    let mut seg: SspSeg = trace_ray2d(m, src.xs, alpha, amp0, ray)?;
    let kind = &m.beam_kind;
    // 'optimal' beam constant
    let epsilon = pick_epsilon(kind, m.omega, src.c, src.gradc, alpha, m.dalpha, m.env.beam.r_loop, m.env.beam.eps_multiplier)?;
    match kind[0] {
        b'R' => influence_cerveny_raycen(m, ray, epsilon, alpha, src.i_beam_window2, src.radius_max, sink),
        b'C' => influence_cerveny_cart(m, ray, epsilon, alpha, src.i_beam_window2, src.radius_max, &mut seg, sink),
        b'g' => influence_geo_hat_raycen(m, ray, alpha, sink),
        b'S' => influence_sgb(m, ray, alpha, sink),
        b'B' | b'b' => influence_geo_cart(m, ray, alpha, true, sink),
        _ => influence_geo_cart(m, ray, alpha, false, sink),
    }
    Ok(())
}

pub(crate) fn source_ctx(m: &Model2D, isz: usize) -> SourceCtx {
    let xs = [0.0, m.env.pos.sz[isz] as f64];
    let mut seg = SspSeg::default();
    let s = m.ssp.eval2(xs, &mut seg);
    let i_beam_window2 = m.env.beam.i_beam_window * m.env.beam.i_beam_window;
    let radius_max = 30.0 * s.c / m.freq; // 30 wavelength max radius
    SourceCtx { xs, c: s.c, gradc: s.gradc, i_beam_window2, radius_max }
}

/// Indices of the beams to trace (all of them, or the single selected beam).
pub(crate) fn beam_list(m: &Model2D) -> Vec<usize> {
    let single = m.env.angles.i_single_alpha;
    (0..m.alpha.len()).filter(|&i| single == 0 || i + 1 == single).collect()
}

fn first_error<T>(v: Vec<Result<T>>) -> Result<Vec<T>> {
    let mut out = Vec::with_capacity(v.len());
    for r in v {
        out.push(r?);
    }
    Ok(out)
}

/// Runs the 2D model.
pub fn run2d(env: &Environment, opts: &RunOptions) -> Result<Output> {
    let m = Model2D::new(env)?;
    par::with_threads(opts.threads, || run2d_inner(&m, opts))
}

fn run2d_inner(m: &Model2D, opts: &RunOptions) -> Result<Output> {
    let env = m.env;
    let rt = m.run_type;
    let nsz = env.pos.sz.len();
    let nrr = m.rr.len();
    let nz = m.nrz_per_range;
    let beams = beam_list(m);
    let nb = beams.len();

    if matches!(m.beam_kind[0], b'R' | b'C') && rt[0] != b'R' && m.delta_r == 0.0 {
        return Err(BhError::fatal("InfluenceCerveny", "Number of ranges must be > 1"));
    }

    match rt[0] {
        b'R' => {
            let mut rays = Vec::new();
            for isz in 0..nsz {
                let src = source_ctx(m, isz);
                let res = par::map_indices(nb, Vec::<Ray2DPt>::new, |ray, k| -> Result<RayPath> {
                    let alpha = m.alpha[beams[k]];
                    let amp0 = source_amplitude(m, alpha, src.c, src.xs);
                    trace_ray2d(m, src.xs, alpha, amp0, ray)?;
                    Ok(ray_path(m, isz, alpha, ray, ray.len()))
                });
                rays.extend(first_error(res)?);
            }
            Ok(Output::Rays(rays))
        }
        b'E' => {
            let mut rays = Vec::new();
            for isz in 0..nsz {
                let src = source_ctx(m, isz);
                let res = par::map_indices(nb, Vec::<Ray2DPt>::new, |ray, k| -> Result<Vec<RayPath>> {
                    let ia = beams[k];
                    let mut sink = EigenSink::default();
                    beam_influence(m, &src, ia, ray, &mut sink)?;
                    Ok(sink.hits.iter().map(|&is| ray_path(m, isz, m.alpha[ia], ray, is)).collect())
                });
                for v in first_error(res)? {
                    rays.extend(v);
                }
            }
            Ok(Output::Eigenrays(rays))
        }
        b'A' | b'a' => {
            const ARRIVALS_STORAGE: usize = 20_000_000;
            const MIN_N_ARR: usize = 10;
            let max_n_arr = (ARRIVALS_STORAGE / (nz * nrr)).max(MIN_N_ARR);
            let line = rt[3] == b'X';
            let mut all = Vec::with_capacity(nsz * nz * nrr);
            for isz in 0..nsz {
                let src = source_ctx(m, isz);
                let mut store = ArrivalStore::new(nz * nrr, max_n_arr);
                // Beams are traced in parallel, a batch at a time, and their arrivals are then
                // merged in beam order, because AddArr depends on the order of the beams.
                let batch = (par::num_threads() * 16).max(1);
                let mut k0 = 0;
                while k0 < nb {
                    let k1 = (k0 + batch).min(nb);
                    let res = par::map_indices(k1 - k0, Vec::<Ray2DPt>::new, |ray, k| -> Result<ArrSink> {
                        let mut sink = ArrSink::default();
                        beam_influence(m, &src, beams[k0 + k], ray, &mut sink)?;
                        Ok(sink)
                    });
                    for (k, sink) in first_error(res)?.into_iter().enumerate() {
                        let src_decl_angle = RAD_DEG * m.alpha[beams[k0 + k]];
                        for a in &sink.list {
                            store.add(
                                a.iz as usize * nrr + a.ir as usize,
                                m.omega,
                                a.amp,
                                a.phase,
                                a.delay,
                                src_decl_angle,
                                0.0,
                                a.rcvr_decl_angle,
                                0.0,
                                a.num_top_bnc,
                                a.num_bot_bnc,
                            );
                        }
                    }
                    k0 = k1;
                }
                all.extend(store.scaled(|idx| arrival_factor_2d(m.rr[idx % nrr], line)));
            }
            Ok(Output::Arrivals(Arrivals { n_sx: 1, n_sy: 1, n_sz: nsz, n_theta: 1, n_rz: nz, n_rr: nrr, arr: all }))
        }
        b'C' | b'S' | b'I' => {
            let mut pressure = vec![Complex32::new(0.0, 0.0); nsz * nz * nrr];
            let coherent = rt[0] == b'C';
            let gaussian = matches!(m.beam_kind[0], b'B' | b'b');
            let use_gpu = match opts.backend {
                Backend::Cpu => false,
                Backend::Auto => crate::gpu::supports(m),
                Backend::Gpu => {
                    if !crate::gpu::supports(m) {
                        return Err(BhError::Gpu(if crate::gpu::available() {
                            "the GPU backend handles geometric hat and Gaussian beams in Cartesian coordinates on a rectilinear receiver grid; use Backend::Auto to fall back to the CPU for other runs".into()
                        } else {
                            "bellhoppers was built without the `gpu` feature".into()
                        }));
                    }
                    true
                }
            };
            for isz in 0..nsz {
                let src = source_ctx(m, isz);
                let mut u: Option<Vec<C64>> = None;
                if use_gpu {
                    match crate::gpu::field_2d(m, &src, &beams, opts) {
                        Ok(v) => u = Some(v),
                        Err(e) => {
                            if opts.backend == Backend::Gpu {
                                return Err(e);
                            }
                        }
                    }
                }
                let mut u = match u {
                    Some(u) => u,
                    None => field_cpu(m, &src, &beams, coherent, gaussian)?,
                };
                scale_pressure(m.dalpha, src.c, m.rr, &mut u, nz, &rt, m.freq);
                for iz in 0..nz {
                    for ir in 0..nrr {
                        let v = u[iz + nz * ir];
                        pressure[(isz * nz + iz) * nrr + ir] = Complex32::new(v.re as f32, v.im as f32);
                    }
                }
            }
            Ok(Output::Field(Field { n_sx: 1, n_sy: 1, n_sz: nsz, n_theta: 1, n_rz: nz, n_rr: nrr, pressure }))
        }
        _ => Err(BhError::fatal("ReadRunType", "Unknown RunType selected")),
    }
}

/// Accumulates the (unscaled) field of one source on the CPU, with one partial field per
/// worker thread.
fn field_cpu(m: &Model2D, src: &SourceCtx, beams: &[usize], coherent: bool, gaussian: bool) -> Result<Vec<C64>> {
    let nz = m.nrz_per_range;
    let n = nz * m.rr.len();
    struct Acc {
        u: Vec<C64>,
        ray: Vec<Ray2DPt>,
        err: Option<BhError>,
    }
    let parts = par::fold_indices(
        beams.len(),
        || Acc { u: vec![C64::new(0.0, 0.0); n], ray: Vec::new(), err: None },
        |acc, k| {
            if acc.err.is_some() {
                return;
            }
            let mut sink = FieldSink { u: &mut acc.u, nz, omega: m.omega, coherent, gaussian };
            if let Err(e) = beam_influence(m, src, beams[k], &mut acc.ray, &mut sink) {
                acc.err = Some(e);
            }
        },
    );
    let mut total: Option<Vec<C64>> = None;
    for p in parts {
        if let Some(e) = p.err {
            return Err(e);
        }
        match total.as_mut() {
            None => total = Some(p.u),
            Some(t) => {
                for (a, b) in t.iter_mut().zip(p.u.iter()) {
                    *a += b;
                }
            }
        }
    }
    Ok(total.unwrap_or_else(|| vec![C64::new(0.0, 0.0); n]))
}
