# Molecular-dynamics benchmarks

The benchmark harness generates neutral charged cubic lattices under the ignored
`build/` directory and runs the Release `md_run` executable without trajectory
or terminal-output overhead.

```sh
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release -DMD_ENABLE_OPENMP=ON
cmake --build build-release -j
python3 benchmarks/run_benchmarks.py \
    --executable build-release/md_run \
    --threads 1,2,4,8,10 \
    --repeats 3
```

Raw repetitions are written to `build/benchmarks/timings.csv`. Use `--only`
with a comma-separated list of benchmark names to run a subset.

An MLX-enabled executable can run the same PME systems through the GPU backend:

```sh
MLX_ENABLE_TF32=0 python3 benchmarks/run_benchmarks.py \
    --executable build-mlx/md_run \
    --output-directory build/benchmarks-mlx \
    --only pme-1000-grid32,pme-4096-grid32,pme-1000-grid64 \
    --pme-backend mlx \
    --threads 1,8 \
    --repeats 3
```

The CSV records the selected PME backend. Compare it with a CPU run using the
same `--only`, thread counts, and repeat count; changing only the executable,
output directory, and `--pme-backend` keeps the generated physical systems
identical.

## Current CPU baseline: Apple M1 Pro

Measured on 2026-11-30 using an Apple M1 Pro with 10 CPU cores and 16 GB RAM,
GNU Fortran 16.2.0, and the Release build. Values are medians of three runs.

| Workload | 1 thread | 2 threads | 4 threads | 8 threads | 10 threads | Best speedup |
|---|---:|---:|---:|---:|---:|---:|
| Direct, 1,000 atoms, 300 steps | 0.398 s | 0.250 s | 0.214 s | 0.260 s | 0.246 s | 1.86x |
| Direct, 4,096 atoms, 150 steps | 0.709 s | 0.504 s | 0.546 s | 0.522 s | 0.408 s | 1.74x |
| PME, 1,000 atoms, 32^3 grid, 100 steps | 0.452 s | 0.314 s | 0.254 s | 0.252 s | 0.260 s | 1.79x |
| PME, 4,096 atoms, 32^3 grid, 60 steps | 0.605 s | 0.478 s | 0.324 s | 0.407 s | 0.383 s | 1.86x |
| PME, 1,000 atoms, 64^3 grid, 40 steps | 0.912 s | 0.554 s | 0.357 s | 0.279 s | 0.317 s | 3.27x |
| NPT direct, 1,000 atoms, 150 steps | 0.312 s | 0.312 s | 0.269 s | 0.263 s | 0.242 s | 1.29x |

Thread-count tuning remains workload-dependent. Four threads were best for the
1,000-atom direct case, eight for the 1,000-atom PME cases, four for the larger
PME case, and ten for the larger direct and NPT cases.

## MLX reciprocal-space comparison

The CPU and MLX backends were then run through the same MLX-linked Release
executable, with identical generated systems. Values are five-run confirmation
medians after influence-cache implementation; speedup is CPU time divided by
MLX time, so values above one favor MLX.

| Workload | CPU, 1 thread | MLX, 1 thread | MLX speedup | CPU, 8 threads | MLX, 8 threads | MLX speedup |
|---|---:|---:|---:|---:|---:|---:|
| PME, 1,000 atoms, 32^3 grid | 0.454 s | 0.381 s | 1.19x | 0.257 s | 0.334 s | 0.77x |
| PME, 4,096 atoms, 32^3 grid | 0.602 s | 0.600 s | 1.00x | 0.406 s | 0.577 s | 0.70x |
| PME, 1,000 atoms, 64^3 grid | 0.940 s | 0.337 s | 2.79x | 0.354 s | 0.330 s | 1.07x |

The current MLX boundary is useful once the FFT dominates: the 64-cubed case is
2.79 times faster than one CPU thread. At 32 cubed, synchronization and host
mesh work leave too little FFT work to amortize the accelerator boundary, so
the eight-thread internal FFT remains faster. Eight-thread CPU results varied
substantially with macOS scheduling; at 64 cubed the two backends should be
treated as effectively tied rather than assigning significance to the 7%
difference in this confirmation run.

## Profile findings

The first profiles identified two algorithmic bottlenecks. Direct iteration of
the exclusion and scaled-1-4 lists replaced the quadratic PME correction, and
an orthorhombic minimum-image fast path replaced the 27-image search for cubic
systems. The new single-thread results quantify their effect: the 4,096-atom
32-cubed PME case fell from 2.217 s to 0.619 s, a 3.58x improvement, while the
4,096-atom direct case fell from 1.256 s to 0.709 s, a 1.77x improvement.

New five-second macOS `sample` profiles used 1,000-particle, 64-cubed, 1,000-step
runs through the same MLX-linked executable. Percentages below are main-thread
samples and approximate:

1. **The internal CPU FFT is now the main serial 64-cubed cost.** Forward and
   inverse transforms accounted for about 2,740 of 3,999 main-thread samples,
   or 69%. This agrees with the strong OpenMP scaling and the MLX single-thread
   speedup at this mesh size.
2. **Persistent influence and conversion storage removes repeated fixed-cell
   work.** The solver now retains the double-precision influence mesh, the MLX
   backend retains its `complex64` device representation, and four host
   conversion buffers are allocated once. The cache invalidates when cell
   vectors change. Relative to the pre-cache medians, MLX improved by 20% for
   1,000 atoms at 32 cubed, 4% for 4,096 atoms at 32 cubed, and 41% at 64 cubed.
3. **GPU evaluation and output synchronization are now the MLX hotspot.** In a
   post-cache profile, the MLX transform boundary occupied about 1,870 of 3,751
   main-thread samples, or 50%. Host PME work outside the boundary occupied
   about 26%. Roughly 83% of transform samples were under the two lazy
   evaluation/copy-out paths; these include GPU FFT execution, synchronization,
   and transfer. The next accelerator phase should reduce the returned spectrum
   to energy and virial scalars on device, leaving only the potential mesh to
   cross back for host force interpolation.
4. **Per-step CPU allocation and pair copying remain visible.** `compute_nonbonded`
   allocates and initializes pair atoms, forces, displacements, two energy
   arrays and overlap flags on every force evaluation, then performs a serial
   deterministic reduction. Persistent work buffers are the lowest-risk next
   improvement.
5. **Thread-count choice cannot be global.** Small direct systems regress past
   four threads, whereas the larger mesh cases continue to improve to eight or
   ten. Production input should therefore benchmark representative systems
   instead of selecting every available CPU core automatically.

The benchmark must be rerun after each optimization. Energy, force, virial and
thread-count determinism tests remain the correctness gate; a faster result is
not accepted if those observables change outside their existing tolerances.
