//! Cubic spline (de Boor's `CSPLINE`, as modified by Wales) and the monotone PCHIP
//! interpolant used for sound speed profiles.

use crate::math::{cdiv, C64};

/// Computes the cubic spline coefficients in place.
///
/// On input `c[i][0]` holds the ordinates (and `c[0][1]`, `c[n-1][1]` the boundary
/// condition data); on output `c[i][0..4]` are the value, slope, curvature and rate of
/// change of curvature at node `i`, so that on `( tau[i], tau[i+1] )`
/// `f(x) = c0 + h ( c1 + h ( c2 / 2 + h c3 / 6 ) )` with `h = x - tau[i]`.
///
/// `ibcbeg`, `ibcend`: 0 = not-a-knot, 1 = slope given, 2 = second derivative given.
pub fn cspline(tau: &[f64], c: &mut [[C64; 4]], n: usize, ibcbeg: i32, ibcend: i32) {
    let l = n - 1;
    let one = C64::new(1.0, 0.0);
    let zero = C64::new(0.0, 0.0);
    let mut g = zero;

    for m in 1..n {
        c[m][2] = C64::new(tau[m] - tau[m - 1], 0.0);
        c[m][3] = cdiv(c[m][0] - c[m - 1][0], c[m][2]);
    }

    // beginning boundary condition
    if ibcbeg == 0 {
        if n > 2 {
            c[0][3] = c[2][2];
            c[0][2] = c[1][2] + c[2][2];
            c[0][1] = cdiv((c[1][2] + 2.0 * c[0][2]) * c[1][3] * c[2][2] + c[1][2] * c[1][2] * c[2][3], c[0][2]);
        } else {
            c[0][3] = one;
            c[0][2] = one;
            c[0][1] = 2.0 * c[1][3];
        }
    } else if ibcbeg == 1 {
        c[0][3] = one;
        c[0][2] = zero;
    } else if ibcbeg == 2 {
        c[0][3] = C64::new(2.0, 0.0);
        c[0][2] = one;
        c[0][1] = 3.0 * c[1][3] - c[0][1] * c[1][2] / 2.0;
    }

    // running calculations to n-1 (not executed if n = 2)
    for m in 1..l {
        g = cdiv(-c[m + 1][2], c[m - 1][3]);
        c[m][1] = g * c[m - 1][1] + 3.0 * (c[m][2] * c[m + 1][3] + c[m + 1][2] * c[m][3]);
        c[m][3] = g * c[m - 1][2] + 2.0 * (c[m][2] + c[m + 1][2]);
    }

    // ending boundary condition
    let nn = n - 1; // index of the last node
    if ibcend != 1 {
        if ibcend == 0 {
            if n == 2 && ibcbeg == 0 {
                c[nn][1] = c[nn][3];
            } else if (n == 3 && ibcbeg == 0) || n == 2 {
                c[nn][1] = 2.0 * c[nn][3];
                c[nn][3] = one;
                g = cdiv(C64::new(-1.0, 0.0), c[nn - 1][3]);
            } else {
                g = c[nn - 1][2] + c[nn][2];
                c[nn][1] = cdiv(
                    (c[nn][2] + 2.0 * g) * c[nn][3] * c[nn - 1][2]
                        + cdiv(c[nn][2] * c[nn][2] * (c[nn - 1][0] - c[nn - 2][0]), c[nn - 1][2]),
                    g,
                );
                g = cdiv(-g, c[nn - 1][3]);
                c[nn][3] = c[nn - 1][2];
            }
        } else if ibcend == 2 {
            c[nn][1] = 3.0 * c[nn][3] + c[nn][1] * c[nn][2] / 2.0;
            c[nn][3] = C64::new(2.0, 0.0);
            g = cdiv(C64::new(-1.0, 0.0), c[nn - 1][3]);
        }

        if ibcbeg > 0 || n > 2 {
            c[nn][3] = g * c[nn - 1][2] + c[nn][3];
            c[nn][1] = cdiv(g * c[nn - 1][1] + c[nn][1], c[nn][3]);
        }
    }

    // run the ending boundary effect back through the equations
    for j in (0..l).rev() {
        c[j][1] = cdiv(c[j][1] - c[j][2] * c[j + 1][1], c[j][3]);
    }

    // final calculations
    for i in 1..n {
        let dtau = c[i][2];
        let divdf1 = cdiv(c[i][0] - c[i - 1][0], dtau);
        let divdf3 = c[i - 1][1] + c[i][1] - 2.0 * divdf1;
        c[i - 1][2] = cdiv(2.0 * (divdf1 - c[i - 1][1] - divdf3), dtau);
        c[i - 1][3] = cdiv(divdf3, dtau) * cdiv(C64::new(6.0, 0.0), dtau);
    }

    // curvature at the last point
    c[nn][2] = c[l - 1][2] + (tau[nn] - tau[l - 1]) * c[l - 1][3];

    // mean value over the entire interval
    c[nn][3] = zero;
    for i in 0..l {
        let dtau = tau[i + 1] - tau[i];
        let add = dtau * (c[i][0] + dtau * (c[i][1] / 2.0 + dtau * (c[i][2] / 6.0 + dtau * c[i][3] / 24.0)));
        c[nn][3] += add;
    }
    c[nn][3] = c[nn][3] / (tau[nn] - tau[0]);
}

/// `SPLINEALL`: spline value, first and second derivative at distance `h` into the interval.
#[inline]
pub fn spline_all(c: &[C64; 4], h: f64) -> (C64, C64, C64) {
    const HALF: f64 = 0.5;
    const SIXTH: f64 = (1.0_f32 / 6.0_f32) as f64; // PARAMETER with single precision arithmetic in the original
    let f = c[0] + h * (c[1] + h * (HALF * c[2] + SIXTH * h * c[3]));
    let fx = c[1] + h * (c[2] + h * HALF * c[3]);
    let fxx = c[2] + h * c[3];
    (f, fx, fxx)
}

fn fprime_interior(del1: f64, del2: f64, fprime: f64) -> f64 {
    if del1 * del2 > 0.0 {
        if del1 > 0.0 {
            fprime.max(0.0).min(3.0 * del1.min(del2))
        } else {
            fprime.min(0.0).max(3.0 * del1.max(del2))
        }
    } else {
        0.0
    }
}

fn fprime_left_end(del1: f64, del2: f64, fprime: f64) -> f64 {
    if del1 * fprime <= 0.0 {
        0.0
    } else if del1 * del2 <= 0.0 && fprime.abs() > (3.0 * del1).abs() {
        3.0 * del1
    } else {
        fprime
    }
}

fn fprime_right_end(del1: f64, del2: f64, fprime: f64) -> f64 {
    if del2 * fprime <= 0.0 {
        0.0
    } else if del1 * del2 <= 0.0 && fprime.abs() > (3.0 * del2).abs() {
        3.0 * del2
    } else {
        fprime
    }
}

fn h_del(x: &[f64], y: &[C64], ix: usize) -> (f64, f64, C64, C64) {
    let h1 = x[ix] - x[ix - 1];
    let h2 = x[ix + 1] - x[ix];
    let del1 = (y[ix] - y[ix - 1]) / h1;
    let del2 = (y[ix + 1] - y[ix]) / h2;
    (h1, h2, del1, del2)
}

/// Monotone piecewise cubic Hermite interpolating polynomial.
/// Returns the coefficients of `c0 + c1 x + c2 x^2 + c3 x^3` on each interval.
pub fn pchip(x: &[f64], y: &[C64], n: usize) -> Vec<[C64; 4]> {
    let zero = C64::new(0.0, 0.0);
    let mut pc = vec![[zero; 4]; n];
    if n == 2 {
        pc[0][0] = y[0];
        pc[0][1] = (y[1] - y[0]) / (x[1] - x[0]);
        return pc;
    }
    for i in 0..n {
        pc[i][0] = y[i];
    }

    // left endpoint (non-centered 3-point difference formula)
    let (h1, h2, del1, del2) = h_del(x, y, 1);
    let fpt = ((2.0 * h1 + h2) * del1 - h1 * del2) / (h1 + h2);
    pc[0][1] = C64::new(
        fprime_left_end(del1.re, del2.re, fpt.re),
        fprime_left_end(del1.im, del2.im, fpt.im),
    );

    // right endpoint
    let (h1, h2, del1, del2) = h_del(x, y, n - 2);
    let fpt = (-h2 * del1 + (h1 + 2.0 * h2) * del2) / (h1 + h2);
    pc[n - 1][1] = C64::new(
        fprime_right_end(del1.re, del2.re, fpt.re),
        fprime_right_end(del1.im, del2.im, fpt.im),
    );

    // cubic spline with the end slopes specified gives the initial estimate inside
    let mut cs = vec![[zero; 4]; n];
    for i in 0..n {
        cs[i][0] = pc[i][0];
    }
    cs[0][1] = pc[0][1];
    cs[n - 1][1] = pc[n - 1][1];
    cspline(x, &mut cs, n, 1, 1);

    for ix in 1..n - 1 {
        let (_, _, del1, del2) = h_del(x, y, ix);
        pc[ix][1] = C64::new(
            fprime_interior(del1.re, del2.re, cs[ix][1].re),
            fprime_interior(del1.im, del2.im, cs[ix][1].im),
        );
    }

    for ix in 0..n - 1 {
        let h = x[ix + 1] - x[ix];
        let f1 = pc[ix][0];
        let f2 = pc[ix + 1][0];
        let f1p = pc[ix][1];
        let f2p = pc[ix + 1][1];
        pc[ix][2] = (3.0 * (f2 - f1) - h * (2.0 * f1p + f2p)) / (h * h);
        pc[ix][3] = (h * (f1p + f2p) - 2.0 * (f2 - f1)) / (h * h * h);
    }
    pc
}
