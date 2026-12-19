//! wgpu implementation of the 2D field calculation.

use crate::error::{BhError, Result};
use crate::influence::{geo_cart_crossings, GeoSeg};
use crate::math::{C64, PI};
use crate::par;
use crate::ray::{source_amplitude, trace_ray2d, Model2D, Ray2DPt};
use crate::run2d::SourceCtx;
use bytemuck::{Pod, Zeroable};
use std::sync::{Arc, Mutex, OnceLock};

/// Receivers per depth block of the acceleration grid.
const BLK: usize = 16;
/// Upper bound on the entries sent to the GPU in one batch.
const MAX_BATCH_ENTRIES: usize = 1 << 20;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct Entry {
    s1: f32,
    n1: f32,
    qn0: f32,
    qn1: f32,
    a: f32,
    sigma_floor: f32,
    ph1: f32,
    att0: f32,
    att1: f32,
    iz_lo: u32,
    iz_hi: u32,
    _pad: u32,
}

/// An entry as seen from one block of receiver depths (see the shader).
#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
struct Ref {
    entry: u32,
    s: f32,
    n: f32,
    ph: f32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct Params {
    nz: u32,
    nr: u32,
    nblk: u32,
    blk: u32,
    coherent: u32,
    gaussian: u32,
    row: u32,
    _pad: u32,
    inc_scale: f32,
    _pad1: [f32; 3],
}

/// A GPU device with the compiled compute pipeline. Cheap to clone through `Arc`; reuse one
/// context for many runs.
pub struct GpuContext {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    adapter: String,
    max_binding: u64,
}

impl GpuContext {
    /// Creates a context on the default adapter (honouring `WGPU_BACKEND` and
    /// `WGPU_ADAPTER_NAME`), preferring a high-performance GPU.
    pub fn new() -> Result<GpuContext> {
        pollster::block_on(Self::new_async())
    }

    async fn new_async() -> Result<GpuContext> {
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor::new_without_display_handle_from_env());
        let adapter = instance
            .request_adapter(&wgpu::RequestAdapterOptions {
                power_preference: wgpu::PowerPreference::HighPerformance,
                force_fallback_adapter: false,
                compatible_surface: None,
                ..Default::default()
            })
            .await
            .map_err(|e| BhError::Gpu(format!("no GPU adapter available: {e}")))?;
        let limits = adapter.limits();
        let (device, queue) = adapter
            .request_device(&wgpu::DeviceDescriptor {
                label: Some("bellhoppers"),
                required_features: wgpu::Features::empty(),
                required_limits: wgpu::Limits {
                    max_storage_buffer_binding_size: limits.max_storage_buffer_binding_size,
                    max_buffer_size: limits.max_buffer_size,
                    ..wgpu::Limits::downlevel_defaults()
                },
                ..Default::default()
            })
            .await
            .map_err(|e| BhError::Gpu(format!("unable to open the GPU device: {e}")))?;
        let info = adapter.get_info();
        Self::build(device, queue, format!("{} ({:?})", info.name, info.backend))
    }

    /// Uses a device the application already owns (for instance the one that renders its UI).
    pub fn from_device(device: wgpu::Device, queue: wgpu::Queue) -> Result<GpuContext> {
        Self::build(device, queue, "application device".to_string())
    }

    fn build(device: wgpu::Device, queue: wgpu::Queue, adapter: String) -> Result<GpuContext> {
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("bellhoppers influence2d"),
            source: wgpu::ShaderSource::Wgsl(include_str!("influence2d.wgsl").into()),
        });
        let storage = |binding: u32, read_only: bool| wgpu::BindGroupLayoutEntry {
            binding,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty: wgpu::BindingType::Buffer {
                ty: wgpu::BufferBindingType::Storage { read_only },
                has_dynamic_offset: false,
                min_binding_size: None,
            },
            count: None,
        };
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("bellhoppers influence2d"),
            entries: &[
                wgpu::BindGroupLayoutEntry {
                    binding: 0,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                storage(1, true),
                storage(2, true),
                storage(3, true),
                storage(4, false),
            ],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("bellhoppers influence2d"),
            bind_group_layouts: &[Some(&layout)],
            immediate_size: 0,
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("bellhoppers influence2d"),
            layout: Some(&pipeline_layout),
            module: &shader,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let max_binding = device.limits().max_storage_buffer_binding_size as u64;
        Ok(GpuContext { device, queue, pipeline, layout, adapter, max_binding })
    }

    /// A process-wide context, created on first use.
    pub fn global() -> Result<Arc<GpuContext>> {
        static GLOBAL: OnceLock<Mutex<Option<Arc<GpuContext>>>> = OnceLock::new();
        let cell = GLOBAL.get_or_init(|| Mutex::new(None));
        let mut guard = cell.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(c) = guard.as_ref() {
            return Ok(c.clone());
        }
        let c = Arc::new(GpuContext::new()?);
        *guard = Some(c.clone());
        Ok(c)
    }

    /// Name of the adapter in use.
    pub fn adapter_name(&self) -> &str {
        &self.adapter
    }

    fn buffer(&self, label: &str, size: u64, usage: wgpu::BufferUsages) -> wgpu::Buffer {
        self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some(label),
            size: size.max(16).next_multiple_of(16),
            usage,
            mapped_at_creation: false,
        })
    }
}

/// One crossing as produced on the CPU: the single precision entry, its range column, and
/// the double precision quantities from which the per-block references are made.
struct Crossing {
    ir: u32,
    e: Entry,
    /// Proportional distance along the segment and signed normal distance at depth
    /// `rz[ iz_lo ]`, and their rates of change with depth.
    s_ref: f64,
    s1: f64,
    n_ref: f64,
    n1: f64,
    /// `omega * tau - phase` at the start of the segment and its change over the segment.
    ph0: f64,
    ph1: f64,
}

/// Packs the segment data for range column `ir`.
fn pack(m: &Model2D, seg: &GeoSeg, ir: usize) -> Option<Crossing> {
    let rz = &m.rz;
    let lo = rz.partition_point(|&z| z < seg.zmin);
    let hi = rz.partition_point(|&z| z <= seg.zmax);
    if lo >= hi {
        return None;
    }
    let dr = m.rr[ir] - seg.x_ray[0];
    let dz = rz[lo] - seg.x_ray[1];
    let omega = m.omega;
    let s1 = seg.rayt[1] / seg.rlen;
    let n1 = seg.rayn[1];
    let ph1 = omega * seg.dtau.re;
    Some(Crossing {
        ir: ir as u32,
        e: Entry {
            s1: s1 as f32,
            n1: n1 as f32,
            qn0: (seg.q_prev / seg.q0) as f32,
            qn1: (seg.dqds / seg.q0) as f32,
            // the absorption up to the start of the segment is folded into the amplitude here,
            // in double precision
            a: (seg.amp * (seg.c / seg.q0).sqrt() * (omega * seg.tau_prev.im).exp()) as f32,
            sigma_floor: seg.sigma_floor as f32,
            ph1: ph1 as f32,
            att0: 0.0,
            att1: (omega * seg.dtau.im) as f32,
            iz_lo: lo as u32,
            iz_hi: hi as u32,
            _pad: 0,
        },
        s_ref: (dr * seg.rayt[0] + dz * seg.rayt[1]) / seg.rlen,
        s1,
        n_ref: dr * seg.rayn[0] + dz * seg.rayn[1],
        n1,
        ph0: omega * seg.tau_prev.re - seg.phase,
        ph1,
    })
}

/// Computes the (unscaled) field of one source: rays on the CPU, influence on the GPU.
pub(crate) fn field_2d(ctx: &GpuContext, m: &Model2D, src: &SourceCtx, beams: &[usize]) -> Result<Vec<C64>> {
    let nz = m.nrz_per_range;
    let nr = m.rr.len();
    let n = nz * nr;
    let gaussian = m.beam_kind[0] == b'B';
    let coherent = m.run_type[0] == b'C';
    let nblk = nz.div_ceil(BLK);
    let ncell = nr * nblk;

    let field_bytes = (n * 8) as u64;
    if field_bytes > ctx.max_binding || ((nz + ncell + 1) * 4) as u64 > ctx.max_binding {
        return Err(BhError::Gpu("the receiver grid is too large for one GPU buffer on this device".into()));
    }
    let max_entries = MAX_BATCH_ENTRIES.min((ctx.max_binding / std::mem::size_of::<Entry>() as u64) as usize).max(1024);

    use wgpu::BufferUsages as U;
    let dev = &ctx.device;
    let field = ctx.buffer("field", field_bytes, U::STORAGE | U::COPY_SRC | U::COPY_DST);
    ctx.queue.write_buffer(&field, 0, &vec![0u8; field.size() as usize]);
    // depth of each receiver relative to the first depth of its block
    let zrel: Vec<u32> = (0..nz).map(|iz| ((m.rz[iz] - m.rz[iz / BLK * BLK]) as f32).to_bits()).collect();
    let index_buf = ctx.buffer("index", ((nz + ncell + 1) * 4) as u64, U::STORAGE | U::COPY_DST);
    ctx.queue.write_buffer(&index_buf, 0, bytemuck::cast_slice(&zrel));
    let params_buf = ctx.buffer("params", std::mem::size_of::<Params>() as u64, U::UNIFORM | U::COPY_DST);

    // dispatch geometry: rows of `row` receivers
    let max_wg = dev.limits().max_compute_workgroups_per_dimension.max(1) as usize;
    let row = (max_wg * 64).min(n.next_multiple_of(64)).max(64);
    let wx = (row / 64) as u32;
    let wy = n.div_ceil(row) as u32;
    let params = Params {
        nz: nz as u32,
        nr: nr as u32,
        nblk: nblk as u32,
        blk: BLK as u32,
        coherent: coherent as u32,
        gaussian: gaussian as u32,
        row: row as u32,
        _pad: 0,
        inc_scale: if gaussian { (2.0 * PI).sqrt() as f32 } else { 1.0 },
        _pad1: [0.0; 3],
    };
    ctx.queue.write_buffer(&params_buf, 0, bytemuck::bytes_of(&params));

    let mut entry_buf: Option<wgpu::Buffer> = None;
    let mut refs_buf: Option<wgpu::Buffer> = None;
    let mut pending: Option<wgpu::SubmissionIndex> = None;

    // Beams are traced in parallel, a chunk at a time; the chunk's entries then go to the GPU,
    // which works on them while the CPU traces the next chunk.
    let chunk = (par::num_threads() * 8).max(8);
    let mut crossings: Vec<Crossing> = Vec::new();
    let mut entries: Vec<Entry> = Vec::new();
    let mut counts = vec![0u32; ncell + 1];
    let mut refs: Vec<Ref> = Vec::new();
    let mut k0 = 0;
    loop {
        let k1 = (k0 + chunk).min(beams.len());
        if k1 > k0 {
            let res = par::map_indices(k1 - k0, Vec::<Ray2DPt>::new, |ray, k| -> Result<Vec<Crossing>> {
                let alpha = m.alpha[beams[k0 + k]];
                let amp0 = source_amplitude(m, alpha, src.c, src.xs);
                trace_ray2d(m, src.xs, alpha, amp0, ray)?;
                let mut out = Vec::new();
                geo_cart_crossings(m, ray, alpha, gaussian, |seg, ir| {
                    if let Some(c) = pack(m, seg, ir) {
                        out.push(c);
                    }
                });
                Ok(out)
            });
            for r in res {
                crossings.extend(r?);
            }
            k0 = k1;
        }
        let done = k0 >= beams.len();
        if crossings.len() >= max_entries / 2 || (done && !crossings.is_empty()) {
            // split the batch if it outgrew a buffer
            let mut start = 0;
            while start < crossings.len() {
                let end = (start + max_entries).min(crossings.len());
                let batch = &crossings[start..end];
                entries.clear();
                entries.extend(batch.iter().map(|c| c.e));

                // acceleration grid: the entries that can reach each ( range, depth block ) cell
                counts.iter_mut().for_each(|c| *c = 0);
                for c in batch {
                    let (b0, b1) = (c.e.iz_lo as usize / BLK, (c.e.iz_hi as usize - 1) / BLK);
                    for b in b0..=b1 {
                        counts[c.ir as usize * nblk + b + 1] += 1;
                    }
                }
                for i in 0..ncell {
                    counts[i + 1] += counts[i];
                }
                let total = counts[ncell] as usize;
                if (total * std::mem::size_of::<Ref>()) as u64 > ctx.max_binding {
                    return Err(BhError::Gpu("a batch of beam entries is too large for one GPU buffer".into()));
                }
                refs.clear();
                refs.resize(total.max(1), Ref::default());
                let mut fill: Vec<u32> = counts[..ncell].to_vec();
                for (i, c) in batch.iter().enumerate() {
                    let lo = c.e.iz_lo as usize;
                    let (b0, b1) = (lo / BLK, (c.e.iz_hi as usize - 1) / BLK);
                    for b in b0..=b1 {
                        let cell = c.ir as usize * nblk + b;
                        // the entry's quantities at the first depth of this block, in double precision
                        let dz = m.rz[b * BLK] - m.rz[lo];
                        let sb = c.s_ref + c.s1 * dz;
                        refs[fill[cell] as usize] = Ref {
                            entry: i as u32,
                            s: sb as f32,
                            n: (c.n_ref + c.n1 * dz) as f32,
                            ph: (c.ph0 + sb * c.ph1).rem_euclid(2.0 * PI) as f32,
                        };
                        fill[cell] += 1;
                    }
                }

                // keep at most one batch queued behind the one the GPU is working on
                if let Some(idx) = pending.take() {
                    let _ = dev.poll(wgpu::PollType::Wait { submission_index: Some(idx), timeout: None });
                }

                let ebytes = (entries.len() * std::mem::size_of::<Entry>()) as u64;
                if entry_buf.as_ref().map(|b| b.size() < ebytes).unwrap_or(true) {
                    entry_buf = Some(ctx.buffer("entries", (ebytes * 5 / 4).min(ctx.max_binding).max(ebytes), U::STORAGE | U::COPY_DST));
                }
                let rbytes = (refs.len() * std::mem::size_of::<Ref>()) as u64;
                if refs_buf.as_ref().map(|b| b.size() < rbytes).unwrap_or(true) {
                    refs_buf = Some(ctx.buffer("refs", (rbytes * 5 / 4).min(ctx.max_binding).max(rbytes), U::STORAGE | U::COPY_DST));
                }
                let (eb, rb) = (entry_buf.as_ref().unwrap(), refs_buf.as_ref().unwrap());
                ctx.queue.write_buffer(eb, 0, bytemuck::cast_slice(&entries));
                ctx.queue.write_buffer(rb, 0, bytemuck::cast_slice(&refs));
                ctx.queue.write_buffer(&index_buf, (nz * 4) as u64, bytemuck::cast_slice(&counts));

                let bind = dev.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("bellhoppers influence2d"),
                    layout: &ctx.layout,
                    entries: &[
                        wgpu::BindGroupEntry { binding: 0, resource: params_buf.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 1, resource: eb.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 2, resource: index_buf.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 3, resource: rb.as_entire_binding() },
                        wgpu::BindGroupEntry { binding: 4, resource: field.as_entire_binding() },
                    ],
                });
                let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("bellhoppers") });
                {
                    let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor { label: Some("influence2d"), timestamp_writes: None });
                    pass.set_pipeline(&ctx.pipeline);
                    pass.set_bind_group(0, &bind, &[]);
                    pass.dispatch_workgroups(wx, wy, 1);
                }
                pending = Some(ctx.queue.submit(Some(enc.finish())));
                start = end;
            }
            crossings.clear();
        }
        if done {
            break;
        }
    }

    // read the field back
    let staging = ctx.buffer("staging", field_bytes, U::MAP_READ | U::COPY_DST);
    let mut enc = dev.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("bellhoppers readback") });
    enc.copy_buffer_to_buffer(&field, 0, &staging, 0, field.size().min(staging.size()));
    ctx.queue.submit(Some(enc.finish()));
    let slice = staging.slice(..);
    let (tx, rx) = std::sync::mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    dev.poll(wgpu::PollType::wait_indefinitely()).map_err(|e| BhError::Gpu(format!("GPU device error: {e}")))?;
    rx.recv()
        .map_err(|e| BhError::Gpu(format!("GPU read-back failed: {e}")))?
        .map_err(|e| BhError::Gpu(format!("GPU read-back failed: {e}")))?;
    let u = {
        let view = slice.get_mapped_range().map_err(|e| BhError::Gpu(format!("GPU read-back failed: {e}")))?;
        let vals: &[f32] = bytemuck::cast_slice(&view[..n * 8]);
        (0..n).map(|i| C64::new(vals[2 * i] as f64, vals[2 * i + 1] as f64)).collect::<Vec<C64>>()
    };
    staging.unmap();
    Ok(u)
}
