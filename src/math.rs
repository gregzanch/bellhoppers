//! Small numeric helpers and constants.

pub use num_complex::Complex64 as C64;

pub const PI: f64 = 3.1415926535897932;
pub const RAD_DEG: f64 = 180.0 / PI;
pub const DEG_RAD: f64 = PI / 180.0;
pub const CI: C64 = C64 { re: 0.0, im: 1.0 };

/// Complex division the way gfortran expands it (Smith's method with range reduction).
/// num_complex divides with the textbook formula, which rounds differently in the last bit.
#[inline(always)]
pub fn cdiv(a: C64, b: C64) -> C64 {
    if b.re.abs() < b.im.abs() {
        let ratio = b.re / b.im;
        let div = b.re * ratio + b.im;
        C64::new((a.re * ratio + a.im) / div, (a.im * ratio - a.re) / div)
    } else {
        let ratio = b.im / b.re;
        let div = b.im * ratio + b.re;
        C64::new((a.im * ratio + a.re) / div, (a.im - a.re * ratio) / div)
    }
}

/// `real / complex` as gfortran evaluates it.
#[inline(always)]
pub fn rdiv(a: f64, b: C64) -> C64 {
    cdiv(C64::new(a, 0.0), b)
}

/// Complex square root following the C library's `csqrt` (which is what Fortran's `SQRT`
/// calls), without the rescaling for arguments near overflow / underflow.
#[inline]
pub fn csqrt(z: C64) -> C64 {
    let (a, b) = (z.re, z.im);
    if b == 0.0 {
        if a < 0.0 {
            C64::new(0.0, (-a).sqrt().copysign(b))
        } else {
            C64::new(a.sqrt().abs(), 0.0_f64.copysign(b))
        }
    } else if a == 0.0 {
        let r = (0.5 * b.abs()).sqrt();
        C64::new(r, r.copysign(b))
    } else {
        let d = a.hypot(b);
        let (r, s);
        if a > 0.0 {
            r = (0.5 * (d + a)).sqrt();
            s = 0.5 * (b / r);
        } else {
            s = (0.5 * (d - a)).sqrt();
            r = (0.5 * (b / s)).abs();
        }
        C64::new(r, s.copysign(b))
    }
}

/// Complex exponential as the C library computes it: one `exp` and one `sincos`.
#[inline(always)]
pub fn cexp(z: C64) -> C64 {
    let e = z.re.exp();
    let (s, c) = z.im.sin_cos();
    C64::new(e * c, e * s)
}

/// Fortran `SPACING( x )` for double precision: the distance to the next representable number.
#[inline]
pub fn spacing(x: f64) -> f64 {
    let ax = x.abs();
    if ax == 0.0 {
        return f64::MIN_POSITIVE;
    }
    if !ax.is_finite() {
        return f64::NAN;
    }
    f64::from_bits(ax.to_bits() + 1) - ax
}

/// The "infinite" range used to extend boundaries: `sqrt( huge ) / 1e5`.
#[inline]
pub fn big_range() -> f64 {
    f64::MAX.sqrt() / 1.0e5
}

/// Fortran `NORM2` as implemented by libgfortran (scaled to avoid overflow). The scaling
/// changes the last bit now and then compared with `sqrt( a² + b² )`, and the boundary
/// tangents are sensitive enough for that to matter when matching BELLHOP step for step.
#[inline]
pub fn norm2(v: &[f64]) -> f64 {
    let mut result = 0.0_f64;
    let mut scale = 1.0_f64;
    for &x in v {
        if x != 0.0 {
            let abs_x = x.abs();
            if scale < abs_x {
                let val = scale / abs_x;
                result = 1.0 + result * (val * val);
                scale = abs_x;
            } else {
                let val = abs_x / scale;
                result += val * val;
            }
        }
    }
    scale * result.sqrt()
}

#[inline(always)]
pub fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

#[inline(always)]
pub fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
pub fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline(always)]
pub fn norm3(a: [f64; 3]) -> f64 {
    norm2(&a)
}

#[inline(always)]
pub fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline(always)]
pub fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
pub fn scale3(s: f64, a: [f64; 3]) -> [f64; 3] {
    [s * a[0], s * a[1], s * a[2]]
}

/// `MAXLOC( x, MASK = x < v )` for a non-decreasing vector, as a 1-based index (0 when the mask is empty).
///
/// Fortran returns the *first* location of the maximum, which matters when the vector has
/// repeated values (e.g. a vertical step in the bathymetry).
#[inline]
pub fn maxloc_less(x: &[f64], v: f64) -> usize {
    let cnt = x.partition_point(|&e| e < v);
    if cnt == 0 {
        return 0;
    }
    let m = x[cnt - 1];
    x[..cnt].partition_point(|&e| e < m) + 1
}

/// Insertion-order preserving sort of a vector, as done by Fortran `Sort`.
pub fn sort_f64(x: &mut [f64]) {
    x.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
}

/// Fortran `SubTab`: if `x(3) == -999.9`, generate `n` equally spaced points in `[x(1), x(2)]`.
/// The vector must hold at least `max(3, n)` entries.
pub fn subtab_f64(x: &mut [f64], n: usize) {
    const FLAG: f64 = -999.9_f32 as f64;
    if n >= 3 && x[2] == FLAG {
        if x[1] == FLAG {
            x[1] = x[0];
        }
        let deltax = (x[1] - x[0]) / (n as f64 - 1.0);
        let x0 = x[0];
        for (i, v) in x.iter_mut().take(n).enumerate() {
            *v = x0 + i as f64 * deltax;
        }
    }
}

/// Single-precision flavour of `SubTab` (source and receiver depths are single precision in BELLHOP).
pub fn subtab_f32(x: &mut [f32], n: usize) {
    const FLAG: f32 = -999.9;
    if n >= 3 && x[2] == FLAG {
        if x[1] == FLAG {
            x[1] = x[0];
        }
        let deltax = (x[1] - x[0]) / (n as f32 - 1.0);
        let x0 = x[0];
        for (i, v) in x.iter_mut().take(n).enumerate() {
            *v = x0 + i as f32 * deltax;
        }
    }
}

/// `monotonic`: non-decreasing.
pub fn monotonic(x: &[f64]) -> bool {
    x.windows(2).all(|w| w[1] >= w[0])
}

/// `equallySpaced` from `monotonicMod`.
pub fn equally_spaced(x: &[f64]) -> bool {
    let n = x.len();
    if n <= 2 {
        return true;
    }
    let dx = (x[n - 1] - x[0]) / (n as f64 - 1.0);
    let maxabs = x.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let tol = 1.0e-3 * dx.abs() + 100.0 * spacing(maxabs);
    x.windows(2).all(|w| ((w[1] - w[0]) - dx).abs() <= tol)
}
