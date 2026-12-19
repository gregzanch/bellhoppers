# bellhoppers

A rewrite in Rust of BELLHOP and BELLHOP3D, the beam tracing models for underwater
acoustics from Michael B. Porter's Acoustics Toolbox. It is one crate with no foreign
code: no Fortran, no C++, no bindings. It runs on all CPU cores and can do the field
calculation on a GPU through [wgpu](https://wgpu.rs).

The Fortran source the port was made from is kept in `at/` for reference and for the
tests. Nothing in `at/` or `bellhopcuda/` is built or linked.

## What is ported

| | |
|---|---|
| 2D BELLHOP | rays, eigenrays, arrivals (ASCII and binary), coherent, semi-coherent and incoherent transmission loss |
| BELLHOP3D | the same run types, in full 3D and in Nx2D |
| Beams, 2D | geometric hat (Cartesian and ray-centered), geometric Gaussian, simple Gaussian, Cerveny (Cartesian and ray-centered) |
| Beams, 3D | geometric hat and Gaussian, each in Cartesian and ray-centered coordinates (Cerveny beams are not available in BELLHOP3D either) |
| Sound speed | c-linear, n²-linear, cubic spline, PCHIP, analytic, range-dependent quadrilateral (2D), hexahedral (3D) |
| Boundaries | vacuum, rigid, acousto-elastic half-space, grain size, reflection coefficient tables, altimetry and bathymetry files (2D lines with linear or curvilinear interpolation, 3D grids, bottom provinces) |
| Sources and receivers | source beam patterns, line and point sources, rectilinear receiver grids, irregular receiver grids in 2D |
| Input and output | the same `.env`, `.bty`, `.ati`, `.ssp`, `.brc`, `.trc`, `.sbp` inputs and `.ray`, `.shd`, `.arr` outputs as the Fortran programs |

Not ported: the Matlab plotting tools, the other Acoustics Toolbox models (Kraken, Scooter,
Sparc), and the `.prt` print file.

## Use as a library

```toml
[dependencies]
bellhoppers = { git = "https://github.com/gregzanch/bellhoppers" }
# with the GPU backend:
# bellhoppers = { git = "https://github.com/gregzanch/bellhoppers", features = ["gpu"] }
```

Build an environment in code:

```rust
use bellhoppers::{Bc, BeamKind, EnvBuilder, RunKind, RunOptions};

let env = EnvBuilder::new(100.0) // frequency in Hz
    .ssp(&[(0.0, 1500.0), (100.0, 1500.0)])
    .bottom(Bc::HalfSpace { cp: 1600.0, cs: 0.0, rho: 1.8, atten_p: 0.5, atten_s: 0.0 })
    .source_depths(&[25.0])
    .receiver_depths(&bellhoppers::linspace(0.0, 100.0, 51))
    .receiver_ranges(&bellhoppers::linspace(100.0, 5000.0, 50))
    .beam_fan(201, -45.0, 45.0)
    .run(RunKind::CoherentTl, BeamKind::Gaussian)
    .build()?;

let out = bellhoppers::run(&env, &RunOptions::default())?;
let field = out.field().unwrap();
println!("TL: {:.1} dB", field.tl(0, 12, 10)); // source depth, receiver depth, range
```

Or read the files BELLHOP reads:

```rust
use bellhoppers::{Environment, RunOptions};

let env = Environment::from_files("at/tests/Munk/MunkB_Coh")?;      // BELLHOP
// let env = Environment::from_files_3d("…/Taiwan/Taiwan3D")?;      // BELLHOP3D
// let env = Environment::from_env_text(text, false)?;              // .env text held in memory
let out = bellhoppers::run(&env, &RunOptions::default())?;
bellhoppers::write_output("MunkB_Coh", &env, &out)?;                // optional: .shd / .ray / .arr
```

`RunOptions` picks the number of threads and the backend (`Backend::Cpu`, `Backend::Gpu`,
`Backend::Auto`). `Output` holds the rays, the arrivals or the complex pressure field.

Cargo features:

- `parallel` (on by default): multithreading with rayon.
- `gpu`: the wgpu backend (Vulkan, Metal, DX12, WebGPU). It uses wgpu 30. An application
  that already has a wgpu device can wrap it with `GpuContext::from_device` and pass it
  in through `RunOptions::gpu`.

## Use from the command line

```
cargo install --path . --features gpu
bellhoppers [--3d] [--gpu | --auto | --cpu] [--threads N] [--quiet] <file root>
```

`bellhoppers MunkB_Coh` reads `MunkB_Coh.env` and writes `MunkB_Coh.shd`, like
`bellhop.exe MunkB_Coh`. `--3d` runs BELLHOP3D.

## How it compares with the Fortran

Every case in the Acoustics Toolbox test folders that the Fortran programs can run
without Matlab was run through both programs and compared.

| | cases | result |
|---|---|---|
| 2D rays and eigenrays | 13 | identical files |
| 2D arrivals | 7 | identical |
| 2D transmission loss | 81 | pressure within 1.7 parts in a million of the peak |
| 3D and Nx2D rays | 16 | identical files |
| 3D and Nx2D transmission loss | 69 | pressure within 2.2 parts in a million of the peak, at most 0.002 dB |

The reference is the Fortran built with gfortran and `-ffp-contract=off`. The toolbox's
stock flags let the compiler fuse multiply and add, which changes the Fortran's own
results by up to several dB in cases with many reflections, so that build is not a fixed
target. The port reproduces the Fortran arithmetic step by step, including its single
precision spots and the way the gfortran runtime computes norms and complex division.

Not compared: about twenty 3D cases where the Fortran needs more than four minutes, and
the cases whose bathymetry is generated by a Matlab script.

A sample of the Fortran results is stored in `tests/reference/`, and `cargo test`
checks the crate against it (20 cases, a few seconds).

## Speed

Measured on a 4-core Xeon cloud machine. Fortran is `bellhop.exe` / `bellhop3d.exe`
on one thread (it has no multithreading). Times in seconds.

| 2D case | Fortran | Rust, 1 thread | Rust, 4 threads |
|---|---|---|---|
| MunkB_Coh | 13.4 | 0.57 | 0.16 |
| arcticB_paraxial | 26.4 | 3.0 | 0.79 |
| freeLine_ParaxialB | 11.1 | 0.97 | 0.26 |
| MunkB_500Hz | 2.8 | 0.61 | 0.17 |
| DickinsB | 2.5 | 1.6 | 0.42 |
| aetB | 26.5 | 18.3 | 4.6 |
| MunkB_Coh_CervenyR | 39.8 | 24.1 | 6.0 |

| 3D case | Fortran | Rust, 1 thread | Rust, 4 threads |
|---|---|---|---|
| Munk slice3dGaussian | 68.0 | 29.6 | 7.5 |
| Munk slice3dHatRaycenInc | 14.1 | 8.5 | 2.2 |
| Taiwan3D | 128.7 | 75.8 | 20.2 |
| Provinces | 31.5 | 26.6 | 8.2 |
| TaiwanNx2D | 20.6 | 14.2 | 5.2 |
| PerfectWedge wedge2d (Nx2D) | 41.7 | 36.5 | 9.2 |
| PenetrableWedge pwedge2d (Nx2D) | 157.5 | 139.1 | 34.9 |

## GPU backend

With the `gpu` feature, the rays are traced on the CPU in double precision and the beam
sum over the receiver grid runs in a compute shader. It covers 2D coherent, semi-coherent
and incoherent runs with geometric hat or Gaussian beams in Cartesian coordinates on a
rectilinear grid. `Backend::Auto` uses the CPU for everything else; `Backend::Gpu`
returns an error instead. BELLHOP3D runs on the CPU only.

The shader works in single precision. On the 82 2D field cases it agrees with the CPU
to a median of 3 parts in a million of the peak, and differs by more than 0.1 dB only at
a few points in deep nulls.

**The GPU path has only been run on a software Vulkan device (llvmpipe).** That shows
it is correct, not how fast it is. It still needs a run on real hardware:

```
cargo test --release --features gpu
cargo run --release --features gpu -- --gpu at/tests/Munk/MunkB_gb
cargo run --release --features gpu -- --cpu at/tests/Munk/MunkB_gb
```

There is no CUDA backend. wgpu reaches NVIDIA cards through Vulkan or DX12.

## Tests

```
cargo test                     # reference cases on the CPU
cargo test --features gpu      # also the GPU path, skipped when no adapter is found
```

`tests/make_reference.py` rebuilds the reference samples from Fortran output files.

## Licence

GPL-3.0-or-later, the licence of the Acoustics Toolbox this is a port of. A program
that links this crate has to be distributed under terms compatible with GPL-3.
