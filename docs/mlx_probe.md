# MLX reciprocal-space PME

The CPU/OpenMP implementation does not depend on MLX. An optional build adds a production reciprocal-space
PME backend and a capability probe for the exact `mlx-fortran` revision used to build it.

The first tested source revision is `hael/mlx-fortran` commit
`8ae5872bf5a5771674bdfc4f0739fba0a460801c`, built with GNU Fortran 16.2.0 against Homebrew `mlx-c` 0.8.0
and MLX 0.32.5. The dependency is under active development; record and retest a new commit instead of assuming
API or numerical compatibility.

## Build mlx-fortran

```bash
git clone https://github.com/hael/mlx-fortran.git build-deps/mlx-fortran-src
cmake -S build-deps/mlx-fortran-src -B build-deps/mlx-fortran-build \
    -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_TESTS=OFF \
    -DFORTLS=OFF \
    -DCMAKE_INSTALL_PREFIX="$PWD/build-deps/mlxf-install"
cmake --build build-deps/mlx-fortran-build --parallel
cmake --install build-deps/mlx-fortran-build --component mlxf
```

`mlx-fortran` requires a compatible shared `mlx-c`. On Apple silicon it can be installed with
`brew install mlx-c` before configuring the library.

## Build and validate the backend

```bash
cmake -S . -B build-mlx \
    -DCMAKE_BUILD_TYPE=Release \
    -DMD_ENABLE_MLX=ON \
    -Dmlxf_DIR="$PWD/build-deps/mlxf-install/lib/cmake/mlxf"
cmake --build build-mlx --parallel
MLX_ENABLE_TF32=0 OMP_NUM_THREADS=1 ./build-mlx/md_mlx_probe
ctest --test-dir build-mlx --output-on-failure
```

Select the backend in a general-system run file with:

```text
electrostatics pme
pme_alpha 0.85
pme_grid 32 32 32
pme_backend mlx
```

The backend is explicit; `cpu` remains the default. A run requesting `mlx` from a build configured without
`MD_ENABLE_MLX=ON` stops with a focused diagnostic.

The probe runs outside OpenMP regions. It checks exact `real32` transfer, a `complex64` 32-cubed FFT round
trip, evaluation latency, active and peak memory, status propagation, and handle teardown on the MLX CPU and
GPU devices available in the process. It also evaluates the same charged triclinic PME system with the CPU
and MLX backends and applies the repository mixed-precision force, energy, virial and net-force contract.

## Backend boundary

The first production path keeps cloud-in-cell charge assignment and force interpolation in `real64` on the
host. MLX receives the complex charge mesh and influence mesh, executes the forward N-D FFT, pointwise
influence multiplication, and inverse N-D FFT as `complex64` GPU operations, and returns the spectrum and
potential mesh. Reciprocal energy and virial are accumulated in `real64` from the returned spectrum.

For a fixed periodic cell, the PME solver retains the double-precision influence mesh and the MLX backend
retains its `complex64` device representation. Input, influence, spectrum, and potential conversion buffers
are allocated once per backend lifetime. A change in any cell vector invalidates both influence caches before
the next transform; this path is exercised by the probe and by an MLX PME NPT smoke run.

This boundary establishes numerical equivalence and isolates MLX resource ownership before moving particle
assignment and force gathering to the device. MLX calls are serialized and must not be made from an OpenMP
parallel region. Every transform restores the caller's default MLX device and verifies that only the owned
persistent influence handle remains live. Backend teardown releases that handle.

## First measurement

On the Apple M1 Pro used for the CPU benchmarks, the pinned build produced:

| device | real transfer round trip | 32-cubed FFT round trip | FFT relative L2 error | peak memory |
| --- | ---: | ---: | ---: | ---: |
| MLX CPU | 7.22 us | 722.35 us | `1.87e-7` | 0.75 MiB |
| MLX GPU | 3.46 us | 442.75 us | `3.80e-7` | 4.75 MiB |

The GPU FFT round trip was 1.63 times faster than the MLX CPU device and stayed far below the probe's
`5e-5` error ceiling. These numbers include one forward and one inverse N-D transform with a synchronization
per measured evaluation. They do not include PME charge assignment or force gathering.

The first end-to-end 16-cubed reciprocal-space comparison produced relative errors of `8.28e-8` for force L2,
`6.42e-8` for energy, `5.08e-8` for virial L2, and `1.19e-7` for net force. The values are recorded as a
baseline, while the executable enforces the limits in `md_precision_module` rather than these machine-specific
measurements.
