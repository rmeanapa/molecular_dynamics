# Molecular dynamics

A small standalone molecular-dynamics code in modern Fortran. Its organization
borrows SIMPLE's separation of concerns:

- `md_system` is the domain object. It owns particles, bonded and nonbonded
  forces, periodic boundaries, integration, and observables.
- `md_topology` owns atom identity, charge, residue and molecule membership,
  bonded connectivity, exclusions, and 1–4 pairs.
- `force_field` reads atom types, masses, Lennard-Jones and bonded parameters,
  the cutoff, unit system, and pair-mixing rule from a text file.
- `md_structure_io` reads and writes versioned coordinate and topology files.
- `md_driver` owns run policy: construction, the timestep loop, sampling, and
  teardown.
- the executable is a thin composition root that prepares one deterministic
  example and invokes the driver.

The current implementation is a serial, three-dimensional fixed-charge
molecular-mechanics reference model. It uses shifted-force Lennard-Jones and
selectable direct Coulomb or particle-mesh Ewald electrostatics, harmonic bonds
and angles, periodic torsions,
cubic or triclinic periodic boundaries, deterministic cell-based Verlet neighbour lists,
the minimum-image convention, velocity-Verlet, and energy minimization.
Seeded Maxwell–Boltzmann velocity generation and BAOAB Langevin dynamics are
also available as driver policies.

## Build and run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
./build/md_run data/argon.run
./build/molecular_dynamics data/argon.ff Ar
ctest --test-dir build --output-on-failure
```

`md_run` is the general-system executable. `molecular_dynamics` is the original
self-contained Argon demonstration.

## Running a general system

Each system is described by coordinate, topology, force-field and run-configuration
files. No Fortran source changes or recompilation are required between systems.
Run a system with:

```sh
./build/md_run path/to/system.run
```

Paths inside the run configuration are resolved relative to the configuration
file, so the input files can be kept together in one movable directory. The
format is versioned, line-oriented and accepts blank lines and `#` comments:

```text
molecular_dynamics_run 1

coordinates system.coordinates
topology system.topology
force_field system.ff

ensemble langevin
timestep 0.002
steps 10000
sample_every 100
neighbor_skin 0.2

velocity_initialization generate
temperature 300.0
velocity_seed 12345
exact_temperature true

minimization conjugate-gradient
minimization_steps 1000
force_tolerance 1.0e-5
initial_step 0.01

electrostatics pme
pme_alpha 3.0
pme_grid 32 32 32
pme_backend cpu

friction 1.0
langevin_seed 67890

trajectory system.trajectory
checkpoint system.checkpoint
end_run
```

The required keys are `coordinates`, `topology`, `force_field`, `timestep`, and
`steps`. `sample_every` defaults to 100. `ensemble` is `nve`, `langevin`, `npt`,
or `constrained` and defaults to `nve`.

- `velocity_initialization` is `input` or `generate`. Generation requires
  `temperature` and `velocity_seed`; `exact_temperature` defaults to false.
- `minimization` is `none`, `steepest-descent` (`sd`), or
  `conjugate-gradient` (`cg`). Its iteration, tolerance and initial-step keys
  have defaults of 1000, `1.0e-6`, and `0.01`.
- `electrostatics` is `direct` or `pme`. PME requires `pme_alpha` and three
  `pme_grid` dimensions of at least four. `pme_backend` is `cpu` by default;
  an MLX-enabled build also accepts `mlx`.
- Langevin and NPT runs require `temperature`, positive `friction`, and
  `langevin_seed`. NPT additionally accepts `target_pressure`,
  `barostat_interval`, `maximum_log_volume_change`, and requires
  `barostat_seed`.
- Constrained runs accept `constraint_tolerance` and `constraint_iterations`.
- `trajectory` and `checkpoint` are optional paths; use `none` or omit the key
  to disable either output.

The bundled `data/argon.run` is a complete NVE example. Configuration errors
report the filename and line number before any simulation begins.

## Force-field format

The native format is intentionally small and versioned:

```text
force_field 1
units reduced
cutoff 2.5
mixing lorentz-berthelot

# atom_type  name  mass  epsilon  sigma
atom_type Ar 1.0 1.0 1.0

# Optional bonded parameter records:
# bond_type     t1 t2       r0       k
# angle_type    t1 t2 t3    theta0   k
# proper_type   t1 t2 t3 t4 n phase  k
# improper_type t1 t2 t3 t4 n phase  k
```

`units` is mandatory. Supported values are `reduced` (`sigma = epsilon = mass =
k_B = 1`) and `nm-ps-kjmol` (nm, ps, kJ/mol, amu, elementary charge and K).
The Coulomb constant is respectively `1` or
`138.93545764438198 kJ mol^-1 nm e^-2`.
Atom-type lookup is case-insensitive. Unlike-type Lennard-Jones pairs use the
Lorentz–Berthelot rules: geometric-mean epsilon and arithmetic-mean sigma. The
bundled example uses reduced units. The executable accepts the force-field path
and atom type for its generated lattice; they default to `data/argon.ff` and
`Ar`.

Topology and force-field data are separate. The topology represents atoms,
charges, residues, molecules, bonds, angles, proper and improper dihedrals,
exclusions, and scaled 1–4 pairs. The force kernel evaluates harmonic bonds and
angles plus periodic proper and improper torsions. Angles and torsion phases in
the file are expressed in degrees; their force constants multiply radians in
the energy functions. Multiple `proper_type` records may describe one type
sequence.

## Coordinate and topology files

Native structure files are formatted, versioned text with one-based atom
indices. A coordinate file contains a full triclinic box and Cartesian
positions. Velocities are optional; when absent, `read_coordinates` returns a
zero-filled velocity array.

```text
molecular_dynamics_coordinates 1
atoms 2
velocities T
box
  10.0 0.0 0.0
   1.0 9.0 0.0
   0.0 0.5 8.0
state
1 2.0 2.0 2.0  0.1 0.0 0.0
2 3.2 2.0 2.0 -0.1 0.0 0.0
end_coordinates
```

The topology format keeps atom identity and connectivity separate from
coordinates and force-field parameters. Sections are always present; a zero
count represents an empty section. Atom, type and residue names are
whitespace-free tokens of at most 32 characters.

```text
molecular_dynamics_topology 1
atoms 2
scales14 0.5 0.8333333333333333
atom_records
1 A1 A -0.1 MOL 1 1
2 B2 B  0.1 MOL 1 1
bonds 1
1 1 2
angles 0
dihedrals 0
impropers 0
exclusions 1
1 1 2
pairs14 0
constraints 0
rigid_waters 0
end_topology
```

`write_coordinates` and `write_topology` generate these schemas with 17-digit
binary64 values. `md_driver%new_from_files(coordinate_file, topology_file,
force_field_file, ...)` composes all three inputs and verifies that their atom
counts and type names are compatible.

Explicit topology exclusions suppress nonbonded interactions. Explicit 1–4
pairs independently apply the topology's Lennard–Jones and Coulomb scale
factors. Observables report Lennard-Jones, Coulomb, bond, angle, proper and
improper energies in addition to aggregate potential and total energies.

Observables also report the center-of-mass-corrected kinetic tensor, interaction
virial tensor, pressure tensor, scalar pressure, volume, pressure unit and a
completeness flag. Reduced-unit force fields report reduced pressure;
`nm-ps-kjmol` fields convert `kJ mol^-1 nm^-3` to bar. Constraint multiplier
virials are not retained yet, so constrained systems mark pressure incomplete.

Direct Coulomb is a deterministic reference implementation using the same
minimum-image, shifted-force cutoff as Lennard-Jones. It is useful for testing
and small demonstrations, but it does not reproduce long-range periodic
electrostatics.

`md_system%enable_pme(alpha, grid, backend)` and
`md_driver%enable_pme(alpha, grid, backend)`
replace direct Coulomb with periodic particle-mesh Ewald electrostatics. The
existing force-field cutoff defines the real-space `erfc(alpha*r)/r` sum. The
reciprocal calculation assigns charges to a triclinic fractional mesh with
cloud-in-cell interpolation, applies the deconvolved Ewald influence function,
and differentiates the assigned mesh energy for consistent particle forces.
It includes self energy, a uniform neutralizing-background term for net-charged
systems, full reciprocal virial accounting, and corrections for exclusions and
scaled 1–4 Coulomb pairs.

```fortran
call driver%enable_pme(alpha=0.85_dp, grid=[16, 16, 16], backend='cpu')
```

Direct Coulomb remains the default and can be restored with `disable_pme()`.
Power-of-two mesh dimensions use the dependency-free internal radix-2 FFT.
Other dimensions automatically use the slower reference DFT fallback. The
inverse transform produces a mesh potential whose assignment-weight derivative
gives energy-consistent particle forces. `pme_parameters(..., backend)` reports
the selected backend. The caller selects alpha and mesh dimensions, each of
which must be at least four. Automatic error tuning remains future work.
Checkpoints store dynamic state but not PME settings, so restart callers must
enable PME again.

An MLX-enabled build adds `backend='mlx'` and the run-file setting
`pme_backend mlx`. The current accelerator path performs the forward transform,
influence-function multiplication, and inverse transform as `complex64` MLX
operations on the GPU. Charge assignment, force interpolation, and reciprocal
energy and virial accumulation remain `real64` host operations. Fixed-cell
influence data and single-precision conversion buffers persist across force
evaluations; cell changes invalidate the influence cache. See
[`docs/mlx_probe.md`](docs/mlx_probe.md) for the pinned dependency build,
validation command, and present scope.

The nonbonded kernel traverses a Verlet pair list extending to `cutoff + skin`.
Periodic cells build the list in lexicographic atom-pair order, so identical
inputs give identical accumulation order. The list is rebuilt when any atom
moves more than half the skin from its reference position. The system and
driver constructors accept an optional `neighbor_skin`; the default is ten
percent of the force-field cutoff. The example reports pair, cell and rebuild
counts after the run.

## Parallel CPU and FFT execution

OpenMP is enabled by default when the Fortran compiler provides it:

```sh
cmake -S . -B build -DMD_ENABLE_OPENMP=ON
cmake --build build -j
OMP_NUM_THREADS=8 ./build/molecular_dynamics
```

Set `MD_ENABLE_OPENMP=OFF` for a strictly serial build. The real-space
nonbonded kernel evaluates neighbor pairs in parallel into per-pair force,
energy, displacement, and virial data. A serial reduction then consumes those
records in the original lexicographic pair order. This avoids force-update
races and preserves the serial floating-point accumulation order across thread
counts. It uses memory proportional to the neighbor-pair count.

The internal three-dimensional FFT parallelizes independent one-dimensional
line transforms. Radix-2 meshes provide the fast path; mixed or non-power-of-two
dimensions remain correct through the reference fallback. Small systems may be
slower with many threads because parallel setup dominates, so production runs
should benchmark an appropriate `OMP_NUM_THREADS` value.

The reproducible CPU/PME benchmark matrix, current baseline, and profiler
findings are documented in [benchmarks/README.md](benchmarks/README.md). Run it
with `python3 benchmarks/run_benchmarks.py` after building `build-release`.

## Optional MLX PME backend

The CPU/OpenMP program does not require MLX. On Apple silicon, an explicit
`MD_ENABLE_MLX=ON` build can link a separately built `mlx-fortran` package and
enable `pme_backend mlx`. The companion probe checks transfers, FFT accuracy,
CPU/GPU evaluation latency, memory use, handle teardown, and end-to-end PME
agreement with the CPU backend.

```sh
cmake -S . -B build-mlx \
    -DCMAKE_BUILD_TYPE=Release \
    -DMD_ENABLE_MLX=ON \
    -Dmlxf_DIR="$PWD/build-deps/mlxf-install/lib/cmake/mlxf"
cmake --build build-mlx -j
MLX_ENABLE_TF32=0 OMP_NUM_THREADS=1 ./build-mlx/md_mlx_probe
```

The tested dependency revision and complete source-build instructions are in
[docs/mlx_probe.md](docs/mlx_probe.md). The CPU backend remains available in an
MLX build and remains the default.

## Periodic simulation cells

`md_box` represents a right-handed cell as a `3 x 3` matrix whose columns are
the three Cartesian lattice vectors. It owns Cartesian/fractional transforms,
fractional wrapping, volume and perpendicular face heights. Minimum images are
selected by testing the 27 lattice translations around the rounded fractional
displacement, which supports ordinary reduced triclinic cells rather than only
orthorhombic boxes.

Existing `new(..., box_length, ...)` constructors remain cubic. Triclinic
callers use `md_system%new_triclinic(..., box_vectors, ...)` or
`md_driver%new_triclinic(...)`. The cutoff may not exceed half the smallest
perpendicular cell height. Neighbor-cell counts are chosen independently along
the three fractional directions.

## Energy minimization

`md_minimizer` provides `steepest-descent` (`sd`) and Polak–Ribiere
`conjugate-gradient` (`cg`) strategies. Both normalize the search direction by
the largest per-atom displacement and use an Armijo backtracking line search,
so `initial_step` is a length rather than a force-dependent scale. Convergence
uses the maximum magnitude of any atom's force.

The strategy may operate directly on an `md_system`, or callers may use
`md_driver%minimize(method, maximum_iterations, force_tolerance, initial_step,
result)`. The result reports convergence, status, accepted iterations, force
evaluations, initial and final energy, maximum force, and the last accepted
step. Minimization updates positions and forces without changing velocities.

## Thermal initialization and dynamics

`md_velocity_generator` samples independent Gaussian components with variance
`k_B T / m`, then removes center-of-mass velocity by default. Optional exact
temperature rescaling is useful for deterministic examples; leaving it off
preserves the sampled Maxwell–Boltzmann distribution. The driver entry point is
`generate_velocities(temperature, seed, exact_temperature)`.

`md_langevin_integrator` implements the BAOAB splitting with friction in
inverse-time units. `md_driver%run_langevin(temperature, friction, seed, ...)`
uses the driver's timestep, step count, and sampling interval. Random numbers
come from a package-owned Park–Miller stream with Box–Muller Gaussian pairs, so
the same positive seed produces the same sequence independently of the
compiler's intrinsic random-number implementation.

Reported temperature removes center-of-mass kinetic energy before applying the
`3N-3` degrees of freedom. Kinetic and total energies still include the full
center-of-mass motion.

## Holonomic constraints

Topology construction accepts general atom-pair constraints with target
distances and rigid three-site water records with O-H and H-H geometry.
Constrained bond pairs do not evaluate their harmonic bond term, and angles
covering a rigid-water triplet do not evaluate a harmonic angle term.
Nonbonded exclusions remain explicit topology data.

`md_constrained_integrator` combines mass-weighted SHAKE-style position
projection with RATTLE velocity projection. Rigid water uses a dedicated
non-iterative, center-of-mass-preserving reconstruction from its predicted
bisector and molecular plane, followed by RATTLE for tangent velocities. The
driver entry point is
`run_constrained(tolerance, maximum_iterations, initial, final, ...)`.

Each independent distance constraint removes one thermal degree of freedom.
Velocity generation automatically projects constrained coordinates and
velocities before optional exact-temperature scaling. Ordinary
velocity-Verlet, Langevin, and minimization currently reject constrained
systems; this prevents accidentally running without projection.

## NPT dynamics

`md_driver%run_npt(...)` combines the existing BAOAB Langevin thermostat with
periodic isotropic Monte Carlo volume moves. Each proposal draws a symmetric
change in `ln(V)`, scales all three triclinic lattice vectors and Cartesian
positions by the same factor, and leaves velocities unchanged. Accepted moves
therefore preserve the cell shape while sampling its volume.

```fortran
type(md_barostat_statistics) :: statistics

call driver%run_npt(temperature=1.0_dp, friction=1.0_dp, &
    target_pressure=0.5_dp, barostat_interval=25, &
    maximum_log_volume_change=0.02_dp, langevin_seed=1234, &
    barostat_seed=5678, initial_values=initial, final_values=final, &
    statistics=statistics)
```

`target_pressure` uses the same unit printed in observables: reduced pressure
for reduced force fields and bar for `nm-ps-kjmol`. The result reports attempted
and accepted moves plus the acceptance fraction. A proposed shrink that would
make the nonbonded cutoff invalid is rejected without changing the state.
Neighbor lists and forces are rebuilt after cell changes; PME remains active
when enabled.

This first barostat scales atoms rather than molecular centers and does not yet
support constrained systems. The Langevin and barostat random streams are not
stored in checkpoint version 1, so an exact stochastic NPT sequence cannot yet
be resumed.

## Trajectories and checkpoints

All driver dynamics methods accept an optional `trajectory_file` keyword.
Frames are written at the driver's sampling interval and include absolute step
and time, triclinic box vectors, positions, velocities, scalar thermodynamics,
momentum, volume, and kinetic, virial and pressure tensors. The matching
`md_trajectory_reader` provides a versioned round-trip reader.

`md_driver%write_checkpoint(filename)` stores the current dynamic state using
17-digit formatted values. `new_from_checkpoint(...)` restores positions,
velocities, triclinic box, timestep, absolute step and time while the caller
supplies topology and force-field data. The native text format is deliberately
portable across architectures and Fortran compilers.

Checkpoints do not yet embed topology, force-field identity, neighbor lists or
stochastic random-stream state. Neighbor lists and forces are rebuilt on load;
deterministic and constrained trajectories restart reproducibly. Exact
continuation of a Langevin random sequence is deferred until random state is
included.

See [docs/design.md](docs/design.md) for ownership rules, the numerical
contract, and planned extensions.
