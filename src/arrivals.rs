//! Arrivals (`ArrMod`): amplitude / delay bookkeeping for each receiver.

use crate::math::{C64, PI, RAD_DEG};
use num_complex::Complex32;

/// Arrivals with essentially the same phase are grouped into one.
const PHASE_TOL: f64 = 0.05_f32 as f64;

/// One arrival, stored in single precision as in BELLHOP.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Arrival {
    pub n_top_bnc: i32,
    pub n_bot_bnc: i32,
    /// Take-off declination / azimuth and arrival declination / azimuth (degrees).
    pub src_decl_angle: f32,
    pub src_azim_angle: f32,
    pub rcvr_decl_angle: f32,
    pub rcvr_azim_angle: f32,
    /// Amplitude and phase (radians while accumulating).
    pub a: f32,
    pub phase: f32,
    /// Complex delay (s).
    pub delay: Complex32,
}

/// Arrival lists for a grid of receivers.
#[derive(Debug, Clone)]
pub struct ArrivalStore {
    pub n_rcvr: usize,
    pub max_n_arr: usize,
    pub arr: Vec<Vec<Arrival>>,
}

impl ArrivalStore {
    pub fn new(n_rcvr: usize, max_n_arr: usize) -> Self {
        ArrivalStore { n_rcvr, max_n_arr, arr: vec![Vec::new(); n_rcvr] }
    }

    /// `AddArr` / `AddArr3D`: adds the amplitude and delay for an arrival into the list of
    /// receiver `idx`, keeping only the strongest arrivals when the list is full and
    /// merging the two bracketing rays of a pair.
    #[allow(clippy::too_many_arguments)]
    pub fn add(
        &mut self,
        idx: usize,
        omega: f64,
        amp: f64,
        phase: f64,
        delay: C64,
        src_decl_angle: f64,
        src_azim_angle: f64,
        rcvr_decl_angle: f64,
        rcvr_azim_angle: f64,
        num_top_bnc: i32,
        num_bot_bnc: i32,
    ) {
        let list = &mut self.arr[idx];
        let nt = list.len();
        let mut new_ray = true;

        // Is this the second bracketing ray of a pair?
        // If so, we want to combine the arrivals to conserve space.
        if nt >= 1 {
            let last = &list[nt - 1];
            let d = delay - C64::new(last.delay.re as f64, last.delay.im as f64);
            if omega * d.norm() < PHASE_TOL && (last.phase as f64 - phase).abs() < PHASE_TOL {
                new_ray = false;
            }
        }

        let delay32 = Complex32::new(delay.re as f32, delay.im as f32);
        if new_ray {
            let a = Arrival {
                a: amp as f32,
                phase: phase as f32,
                delay: delay32,
                src_decl_angle: src_decl_angle as f32,
                src_azim_angle: src_azim_angle as f32,
                rcvr_decl_angle: rcvr_decl_angle as f32,
                rcvr_azim_angle: rcvr_azim_angle as f32,
                n_top_bnc: num_top_bnc,
                n_bot_bnc: num_bot_bnc,
            };
            if nt >= self.max_n_arr {
                // no space available: replace the weakest arrival
                let mut imin = 0;
                for (i, e) in list.iter().enumerate() {
                    if e.a < list[imin].a {
                        imin = i;
                    }
                }
                if amp > list[imin].a as f64 {
                    list[imin] = a;
                }
            } else {
                list.push(a);
            }
        } else {
            // not a new ray: weight old ray information vs. new, based on amplitude of the arrival
            let last = &mut list[nt - 1];
            let amp_tot = last.a + amp as f32;
            if amp_tot.abs() > f32::EPSILON {
                // 0/0 happens in rare case with axial ray at a cusp
                let w1 = last.a / amp_tot;
                let w2 = amp as f32 / amp_tot;
                last.delay = w1 * last.delay + w2 * delay32;
                last.a = amp_tot;
                last.src_decl_angle = w1 * last.src_decl_angle + w2 * src_decl_angle as f32;
                last.src_azim_angle = w1 * last.src_azim_angle + w2 * src_azim_angle as f32;
                last.rcvr_decl_angle = w1 * last.rcvr_decl_angle + w2 * rcvr_decl_angle as f32;
                last.rcvr_azim_angle = w1 * last.rcvr_azim_angle + w2 * rcvr_azim_angle as f32;
            }
        }
    }

    /// Applies the output scaling of `WriteArrivals*`: amplitudes are multiplied by
    /// `factor( receiver )` and phases converted to degrees.
    pub fn scaled(&self, factor: impl Fn(usize) -> f64) -> Vec<Vec<Arrival>> {
        self.arr
            .iter()
            .enumerate()
            .map(|(i, l)| {
                let f = factor(i) as f32;
                l.iter()
                    .map(|a| Arrival { a: f * a.a, phase: RAD_DEG as f32 * a.phase, ..*a })
                    .collect()
            })
            .collect()
    }
}

/// The spreading factor applied to arrival amplitudes at range `r` in the 2D model.
pub fn arrival_factor_2d(r: f64, line_source: bool) -> f64 {
    if line_source {
        4.0 * PI.sqrt()
    } else if r == 0.0 {
        1.0e5 // avoid /0 at origin
    } else {
        1.0 / r.sqrt() // cyl. spreading
    }
}
