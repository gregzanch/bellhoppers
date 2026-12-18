// Beam influence of the geometric (hat and Gaussian) Cartesian beams on a rectilinear
// receiver grid.
//
// The CPU traces the rays in double precision and, for every ( ray segment, receiver range )
// pair that brackets a receiver range, emits one `Entry`. Everything that needs double
// precision (the phase and the position of the receivers relative to the ray) is reduced on
// the CPU: for each block of neighbouring receiver depths that the beam can reach, a `Ref`
// carries those quantities at the first depth of the block, and this shader only has to
// extrapolate them over the few metres to the receiver, which single precision does well.
//
// One invocation handles one receiver and gathers the beams that reach it, so no two
// invocations ever write the same element of the field.

struct Params {
    nz: u32,
    nr: u32,
    nblk: u32,        // depth blocks per range column
    blk: u32,         // receivers per depth block
    is_coherent: u32,
    is_gaussian: u32,
    row: u32,         // receivers per dispatch row
    _pad: u32,
    inc_scale: f32,   // sqrt( 2 pi ) for Gaussian beams in an incoherent sum
    _pad1: f32,
    _pad2: f32,
    _pad3: f32,
};

struct Entry {
    s1: f32,          // change of the proportional distance along the segment per metre of depth
    n1: f32,          // change of the signed normal distance per metre of depth
    qn0: f32,         // q / q0 at the start of the segment
    qn1: f32,         // change of q / q0 over the segment
    a: f32,           // amplitude factor
    sigma_floor: f32, // Gaussian beams: floor on the beam width
    ph1: f32,         // omega * ( change of tau over the segment )
    att0: f32,        // unused (the absorption up to the segment is folded into a)
    att1: f32,        // omega * ( change of Im( tau ) over the segment )
    iz_lo: u32,       // receivers iz_lo .. iz_hi - 1 are within reach of the beam
    iz_hi: u32,
    _pad: u32,
};

struct Ref {
    entry: u32,       // which entry
    s: f32,           // proportional distance along the segment at the block's first depth
    n: f32,           // signed normal distance to the ray there
    ph: f32,          // omega * tau - phase there, modulo 2 pi
};

@group(0) @binding(0) var<uniform> P: Params;
@group(0) @binding(1) var<storage, read> entries: array<Entry>;
// index[ 0 .. nz ): depth of each receiver relative to the first depth of its block (as bits);
// index[ nz .. nz + ncell ]: where the list of each ( range, depth block ) cell starts in refs.
@group(0) @binding(2) var<storage, read> index: array<u32>;
@group(0) @binding(3) var<storage, read> refs: array<Ref>;
@group(0) @binding(4) var<storage, read_write> field: array<vec2<f32>>;

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let idx = gid.y * P.row + gid.x;
    if (gid.x >= P.row || idx >= P.nz * P.nr) {
        return;
    }
    let iz = idx % P.nz;
    let ir = idx / P.nz;
    let cell = P.nz + ir * P.nblk + iz / P.blk;
    let zp = bitcast<f32>(index[iz]);

    var acc = vec2<f32>(0.0, 0.0);
    let k1 = index[cell + 1u];
    for (var k = index[cell]; k < k1; k = k + 1u) {
        let r = refs[k];
        let e = entries[r.entry];
        if (iz < e.iz_lo || iz >= e.iz_hi) {
            continue;
        }
        let ds = e.s1 * zp;
        let s = r.s + ds;                  // proportional distance along ray
        let n = abs(r.n + e.n1 * zp);      // normal distance to ray
        let qn = e.qn0 + s * e.qn1;        // interpolated q / q0

        var cnst: f32;
        var w: f32;
        if (P.is_gaussian != 0u) {
            var sigma = abs(qn);                      // beam radius
            let sigma1 = max(sigma, e.sigma_floor);   // min lambda, unless near
            if (n >= 4.0 * sigma1) {
                continue;
            }
            sigma = max(sigma, 1.0e-10 * sigma1);
            cnst = e.a / sqrt(sigma);
            let t = n / sigma1;
            w = (sigma / sigma1) * exp(-0.5 * t * t); // Gaussian decay
        } else {
            let radius = abs(qn);                     // beam radius
            if (n >= radius) {
                continue;
            }
            cnst = e.a / sqrt(radius);
            w = (radius - n) / radius;                // hat function: 1 on center, 0 on edge
        }

        // absorption is only interpolated within the segment
        let att = exp(clamp(s, 0.0, 1.0) * e.att1);

        if (P.is_coherent != 0u) {
            var arg = r.ph + ds * e.ph1;
            // phase shift at caustics
            if ((qn <= 0.0 && e.qn0 > 0.0) || (qn >= 0.0 && e.qn0 < 0.0)) {
                arg = arg - 1.5707963267948966;
            }
            let mag = cnst * w * att;
            acc = acc + vec2<f32>(mag * cos(arg), -mag * sin(arg));
        } else {
            let v = cnst * att;
            acc.x = acc.x + v * v * w * P.inc_scale;
        }
    }
    field[idx] = field[idx] + acc;
}
