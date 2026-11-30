# Domain-driver design

The project keeps physics separate from execution policy:

```text
application
    |
    v
md_driver       setup, minimization/run selection, sampling, teardown
    |
    +----------> md_minimizer     optimization strategy and line search
    +----------> md_thermal       velocity generation and BAOAB Langevin
    +----------> md_barostat      isotropic Monte Carlo NPT volume moves
    +----------> constrained      SHAKE/RATTLE integration policy
    |
    v
md_system       instantiated state, forces, boundaries, observables
    | \
    |  +-------> md_box            periodic-cell geometry and transforms
    |  +-------> md_topology       atoms, molecules and connectivity
    |  +-------> md_neighbor_list periodic cells and Verlet pairs
    |  +-------> md_pme           mesh Ewald electrostatics
    |  +-------> constraint_solver distance and rigid-water projection
    |
    v
force_field     typed masses and pair parameters

md_random       deterministic uniform and Gaussian random stream

md_io           versioned trajectory and checkpoint serialization

md_structure_io versioned coordinate and topology adapters

md_fft          internal radix-2 FFT and reference DFT fallback
```

## Domain contract

`md_system` owns all particle arrays plus loaded topology and force-field
values. Its public operations are `new`, `step`, `observables`, `particle`,
`configuration`, `phase_space`, `set_positions`, `set_velocities`, `set_state`,
`neighbor_statistics`, and `kill`. The state operations are the controlled
interface used by integration and optimization strategies. The domain performs
no terminal or file I/O and contains no run loop.

`md_box` owns the periodic cell as a matrix `H` whose columns are Cartesian
lattice vectors. Construction requires a nonsingular right-handed matrix with
positive determinant. Cartesian and fractional coordinates satisfy

```text
x = H s,                 s = H^-1 x.
```

Wrapping applies modulo one to each fractional component. The closest-image
operation starts from the rounded fractional displacement and evaluates the 27
neighboring lattice translations, choosing the shortest Cartesian candidate in
deterministic offset order. This supports normal reduced triclinic cells;
highly pathological, unreduced lattice bases should be reduced before input.

The cell volume is `det(H)`. The perpendicular height for direction `a` is
`det(H)/|b x c|`, with cyclic definitions for the other directions. A
force-field cutoff may not exceed half the smallest height. Cubic constructors
build diagonal `H`; `new_triclinic` accepts the full matrix. Positions and
velocities remain Cartesian throughout the public API.

`force_field` owns the file parser and typed parameters. The native version-1
format supplies an explicit unit system, a global cutoff, and named atom types
with mass, epsilon, and sigma. Pair parameters use Lorentz–Berthelot mixing.
Supported unit systems are reduced units and `nm-ps-kjmol`; the latter uses nm,
ps, kJ/mol, amu, elementary charge and K. Temperature uses the corresponding
Boltzmann constant. Electrostatics uses a unit-aware Coulomb constant of `1` in
reduced units and `138.93545764438198 kJ mol^-1 nm e^-2` in physical units.

`md_topology` owns atom names and types, partial charges, residue and molecule
membership, bonds, angles, proper and improper dihedrals, exclusions, explicit
1–4 pairs and their scale factors, fixed-distance constraint pairs, and rigid
three-site water geometry. It contains no coordinates or force-field
parameters. The force kernel resolves topology type names once during system
construction.

The Phase 1B bonded energy is

```text
U_bond     = 1/2 k_r (r-r0)^2
U_angle    = 1/2 k_theta (theta-theta0)^2
U_torsion  = k_phi [1 + cos(n phi - phase)]
```

Proper torsions may contain multiple periodic terms. Improper torsions use the
same periodic functional form in this first format. Bond, angle and torsion
forces are analytic; Cartesian finite differences of the total bonded energy
validate their signs and geometry. Bonded vectors use the minimum-image
convention.

Topology exclusions remove both interactions for a pair from the nonbonded
kernel. A listed 1–4 pair independently uses the topology's Lennard-Jones and
Coulomb scale factors. Exclusions take precedence when a pair is present in
both lists.

For a minimum-image pair distance `r`, the raw potential is

```text
U(r) = 4 epsilon [(sigma/r)^12 - (sigma/r)^6].
```

The implementation uses the shifted-force form below the cutoff `rc`:

```text
U_sf(r) = U(r) - U(rc) - (r - rc) U'(rc)
F_sf(r) = F(r) - F(rc)
```

Both potential and force are zero at and above the cutoff. The cutoff must not
exceed half the cubic box length.

For topology charges `q_i` and `q_j`, Phase 1C adds the direct pair potential

```text
U_c(r) = k_e q_i q_j / r.
```

It uses the same shifted-force construction and cutoff as Lennard-Jones. This
is a deterministic reference electrostatics method, not a long-range periodic
method: it includes one minimum-image pair and no reciprocal-space term,
reaction field, or net-charge correction.

## Particle-mesh Ewald contract

PME is an optional `md_system` electrostatics strategy. Direct shifted-force
Coulomb remains the construction default; `enable_pme(alpha, grid, backend)`
switches a constructed system and immediately recomputes its forces. The
backend defaults to `cpu`. The driver exposes the same operation plus
`disable_pme` and `pme_parameters`.

For Ewald coefficient `alpha`, PME replaces the direct real-space term by

```text
U_real(r) = k_e q_i q_j erfc(alpha r) / r,       r < cutoff.
```

Charges are assigned to the periodic fractional mesh with cloud-in-cell
weights. Power-of-two dimensions use an internal radix-2 FFT; other dimensions
use a separable reference DFT. For reciprocal lattice vector `k != 0`, the
influence function is

```text
G(k) = exp[-k^2/(4 alpha^2)] / [k^2 |B_CIC(k)|^2],
U_rec = (2 pi k_e / V) sum_k G(k) |rho_mesh(k)|^2.
```

An inverse transform of `G(k) rho_mesh(k)` produces the mesh potential.
Differentiating the same assignment weights while interpolating this potential
gives Cartesian particle forces, so reciprocal forces are finite-difference
consistent with the reported mesh energy. This changes reciprocal force work
from particles times reciprocal modes to FFT work plus an eight-node stencil
per particle. The implementation adds `-k_e alpha sum(q_i^2)/sqrt(pi)` self energy
and the conducting-boundary uniform-background term
`-k_e pi Q^2/(2 alpha^2 V)`. Thus non-neutral cells are defined using a
neutralizing plasma rather than rejected.

The full reciprocal sum contains every charge pair. For an excluded or scaled
1–4 pair with Coulomb scale `s`, PME adds the standard local correction

```text
U_correction = -(1-s) k_e q_i q_j erf(alpha r_ij) / r_ij.
```

Real-space pair virials, reciprocal Ewald stress, the background contribution,
and special-pair correction virials all enter the existing pressure tensor.
The reciprocal implementation accepts triclinic boxes and arbitrary mesh
dimensions of at least four.

The radix-2 backend intentionally has no external FFT dependency and
parallelizes independent line transforms with OpenMP when available. The
reference fallback preserves arbitrary grid support and supplies a direct
validation oracle. Alpha and mesh selection remain explicit; automatic
accuracy tuning is deferred. Checkpoint version 1 does not persist PME
settings, so restart orchestration must re-enable the strategy.

When built with `MD_ENABLE_MLX=ON`, the `mlx` backend owns the reciprocal mesh
transform boundary. Cloud-in-cell charge assignment remains a double-precision
host domain operation. The charge and influence meshes cross the backend
boundary as `complex64`; MLX performs the forward transform, influence
multiplication and inverse transform on its GPU device. The spectrum and mesh
potential return to the host, where reciprocal energy, virial and particle
force interpolation use double precision. The backend restores the caller's
MLX device and releases every transient array handle after each force
evaluation. The influence mesh is cached in double precision by the solver and
as a `complex64` device array by the MLX backend while cell vectors remain
unchanged. Cell changes invalidate both caches before the next evaluation.

`md_observables` reports kinetic, Lennard-Jones, Coulomb, bond, angle, proper,
improper, aggregate potential and total energies. The potential is recomputed
from its six components after every force evaluation.

## Virial and pressure contract

Each force kernel accumulates the translation-invariant interaction virial

```text
W = sum_interactions r_ij (outer) F_ij.
```

Pair terms use their minimum-image displacement and total pair force. Angles
and torsions use local unwrapped vectors relative to a bonded reference atom,
so the same definition extends to many-body forces without depending on the
wrapped absolute origin. Rotational invariance makes the completed tensor
symmetric up to floating-point roundoff.

The kinetic tensor removes center-of-mass streaming velocity:

```text
K = sum_i m_i (v_i-v_cm) (outer) (v_i-v_cm).
```

For volume `V`, the reported pressure tensor and scalar pressure are

```text
P_tensor = conversion * (K + W) / V
P        = trace(P_tensor)/3.
```

The conversion is one for reduced units. For `nm-ps-kjmol`,
`1 kJ mol^-1 nm^-3 = 16.605390671738468 bar`. Observables include the volume,
unit label and `pressure_is_complete`. Constraint multiplier virials are not
retained in the current SHAKE/RATTLE implementation, so constrained systems
return the available kinetic and force virial while setting completeness false.

One velocity-Verlet step is a half velocity update, a full position update and
periodic wrap, a force recalculation, and the second half velocity update.

## Neighbour-list contract

`md_neighbor_list` owns the nonbonded candidate pairs and the reference
positions used for rebuild decisions. Its list radius is `cutoff + skin`.
Periodic fractional cells have perpendicular width at least the list radius,
so only the current and 26 surrounding cells need inspection. Cell counts are
chosen independently from the three box heights. Aliased neighbor cells in
one- and two-cell dimensions are deduplicated.

Pairs are stored with `i < j` in lexicographic order regardless of their cell
assignment. This makes force accumulation deterministic across rebuilds. A
list rebuild occurs when the minimum-image displacement of any atom from its
reference position is greater than half the skin; equality remains safe because
the list includes its outer boundary. The initial construction counts as the
first build.

`md_system` and `md_driver` accept an optional skin distance. When omitted it
is ten percent of the force-field cutoff. This is execution configuration, not
a force-field parameter. The cell builder remains correct when the list radius
is larger than half the box by falling back to fewer cells, including one cell
containing all atoms.
All distance filtering uses the box's triclinic closest-image operation.

## Parallel CPU contract

OpenMP support is a build option and is enabled when `MD_ENABLE_OPENMP=ON` and
the compiler provides OpenMP Fortran. Without it, standard Fortran ignores the
directives and the same sources execute serially.

The real-space nonbonded loop is split into two stages. A static OpenMP loop
evaluates each lexicographically ordered neighbor pair into independent buffer
records containing atom indices, force, displacement, Lennard-Jones energy,
and Coulomb energy. A serial pass then accumulates those records in their
original order. This design has three deliberate properties:

- threads never update a shared atom force, energy, or virial;
- one-thread and multi-thread reductions use the same floating-point order;
- overlap errors are recorded per pair and reported after the parallel region.

The cost is storage proportional to the neighbor-pair count. This is preferred
to atomics for the deterministic CPU reference implementation. The internal
FFT likewise parallelizes independent one-dimensional line transforms with
static scheduling. `OMP_NUM_THREADS` controls runtime thread count; very small
systems may run faster with one thread because the parallel regions have fixed
setup cost.

## Minimization contract

`md_minimizer` is an orchestration strategy over the domain's energy and force
evaluation. It never implements force terms itself. Two methods are available:

```text
steepest descent:       d_k = F_k
Polak-Ribiere CG:       beta_k = max(0, F_k . (F_k-F_(k-1)) / |F_(k-1)|^2)
                        d_k = F_k + beta_k d_(k-1)
```

Because force is the negative energy gradient, a valid direction satisfies
`F . d > 0`. Conjugate gradient restarts with the force if that descent test
fails, if its line search fails, or every `3N` accepted iterations.

The direction is normalized so the largest atom-direction magnitude is one.
The trial parameter is therefore a maximum Cartesian displacement. Both
methods use backtracking until the Armijo condition

```text
E(x + alpha d) <= E(x) + c1 alpha grad(E).d
```

is satisfied. The defaults are `c1 = 10^-4`, a one-half backtracking factor,
and 50 trial evaluations. A rejected search restores the last accepted
configuration. Convergence means the largest per-atom force magnitude is no
greater than the requested tolerance. Results distinguish `converged`,
`maximum-iterations`, and `line-search-failed` outcomes and include evaluation
counts and energies. Positions and forces change; velocities do not.

## Thermal-policy contract

`md_random_stream` uses the 31-bit Park–Miller recurrence and Box–Muller
Gaussian pairs. Its integer multiplication is performed in 64 bits without
overflow. A positive seed fully determines the stream, avoiding dependence on
compiler-specific intrinsic random generators.

For each Cartesian velocity component, `md_velocity_generator` samples

```text
v_i = sqrt(k_B T / m_i) R_i,       R_i ~ Normal(0,1).
```

It removes center-of-mass velocity by default. Optional rescaling makes the
instantaneous thermal temperature exactly equal to the target; without it, the
unmodified Maxwell–Boltzmann sample has the target only in expectation.

`md_langevin_integrator` uses the BAOAB splitting:

```text
B: v <- v + dt F/(2m)
A: x <- x + dt v/2
O: v <- exp(-gamma dt) v
         + sqrt([1-exp(-2 gamma dt)] k_B T/m) R
A: x <- x + dt v/2
B: v <- v + dt F_new/(2m)
```

Only the completed position update triggers a force evaluation. Temperature and
friction use the force field's unit system; friction has inverse-time units.
Unlike deterministic velocity-Verlet, Langevin dynamics does not conserve
energy or momentum. Reported temperature subtracts center-of-mass kinetic
energy and uses `3N-3` degrees of freedom, while reported kinetic and total
energies remain the full physical values.

## Constraint contract

General topology constraints contain an atom pair and target distance. A rigid
water record contains ordered O, H1 and H2 atoms plus one O-H and one H-H
distance. Records reject nonpositive geometry, impossible water triangles,
duplicate pairs and overlapping water molecules. A constrained bond omits its
harmonic bond term. A harmonic angle spanning the three atoms of a rigid water
is also omitted. Nonbonded exclusions are deliberately separate and must be
provided by the topology.

For a general distance constraint, the SHAKE-style position sweep applies an
inverse-mass-weighted correction along the current minimum-image pair vector.
Each isolated pair is satisfied exactly in one correction; coupled networks
iterate in deterministic topology order until their largest absolute distance
error reaches the requested tolerance.

RATTLE iteratively removes the radial relative velocity:

```text
lambda = -r_ij . v_ij / [|r_ij|^2 (1/m_i + 1/m_j)]
v_i <- v_i + lambda r_ij/m_i
v_j <- v_j - lambda r_ij/m_j
```

These pair impulses preserve linear and angular momentum. The velocity error
criterion is `|r_ij.v_ij|/d_ij`.

Rigid water uses a dedicated non-iterative position projection. Predicted
coordinates are unwrapped around oxygen; their bisector and in-plane transverse
axis orient the requested triangle, and oxygen is translated so the
mass-weighted center of mass is unchanged. The three O-H, O-H and H-H tangent
conditions then use RATTLE. This is a compact SETTLE-style reconstruction, not
the original SETTLE polynomial implementation.

The constrained velocity-Verlet strategy performs a half force kick, full
drift, position projection, force evaluation, second half kick and velocity
projection. Position corrections update the half-step velocities. Initial
coordinates and velocities are projected before sampling step zero. Constraint
count reduces the thermal degrees of freedom; a rigid water removes three.

Thermal velocity generation also projects constrained states before optional
exact-temperature rescaling. Scaling tangent velocities preserves RATTLE.
Ordinary velocity-Verlet, BAOAB Langevin and minimization explicitly reject
constrained systems until constraint-aware versions of those policies exist.

## Driver contract

`md_driver` owns an allocatable `md_system`, timestep, step count, and sampling
interval. During `new`, it reads a force-field file and combines it with the
caller-owned topology and initial coordinates; `new_triclinic` accepts three
lattice vectors instead of a cubic length. `new_from_files` composes native
coordinate and topology files with a force field while keeping parsing in the
I/O adapter. `minimize` constructs and runs the requested minimization
strategy. `generate_velocities` applies the seeded
thermal initializer. `run` performs velocity-Verlet, `run_langevin` performs
BAOAB, `run_npt` composes BAOAB with Monte Carlo volume moves, and
`run_constrained` performs SHAKE/RATTLE velocity-Verlet. They return initial and
final observables and optionally write sampled observables to a caller-provided
Fortran unit. The NPT path also returns volume-move statistics. The driver
delegates physics to the domain and numerical policy to the selected strategy.

The driver tracks absolute step and time. Every run method may create a native
trajectory sampled at the same interval as terminal observables. `progress`
returns the current counters, `write_checkpoint` serializes the current dynamic
state, and `new_from_checkpoint` restores it before continuing.

Initial positions and velocities are explicit inputs. Lattice construction,
random velocity sampling, thermostats, and barostats are policies outside the
first domain object.

## NPT and barostat contract

`md_monte_carlo_barostat` is an orchestration strategy over controlled
`md_system` cell mutation. At a configured dynamics-step interval it proposes

```text
delta ~ uniform[-maximum_log_volume_change, +maximum_log_volume_change]
V' = V exp(delta),                 H' = exp(delta/3) H
r_i' = exp(delta/3) r_i.
```

The domain validates the candidate triclinic box, rejects boxes whose minimum
height would violate the force-field cutoff, rebuilds the neighbor list, and
recomputes all forces. PME configuration survives this operation. Velocities
are not rescaled.

For `N` atoms, potential energies `U` and external pressure `P`, the move is
accepted with log probability

```text
ln A = -beta [(U' - U) + P(V' - V)] + N ln(V'/V).
```

The pressure argument uses the observable pressure unit. The strategy divides
by the force field's pressure conversion before applying the acceptance rule,
so a physical-unit caller supplies bar while the energy calculation uses
`kJ mol^-1 nm^-3`. Rejected moves restore the original box and positions and
recompute forces. Statistics expose attempted moves, accepted moves, and the
acceptance fraction.

`md_driver%run_npt` advances BAOAB Langevin dynamics and then attempts a volume
move on scheduled absolute steps. Sampling and trajectories occur after the
move, so every frame contains the active box. This is an atom-scaled isotropic
NPT implementation. Constrained systems are rejected until molecular-center
scaling and constraint projection are integrated. Checkpoint version 1 stores
the resulting dynamic box but not either random stream.

## Structure-I/O contract

`md_structure_io` is an adapter above the domain. It does not own simulation
state or add file parsing to `md_topology` or `md_system`. Its native
coordinate and topology schemas are formatted text with explicit version
headers, ordered labels, one-based indexed records, and terminators.

A coordinate file stores the atom count, a velocity-presence flag, the full
`3 x 3` cell matrix, and Cartesian positions with optional Cartesian
velocities. Reading a position-only file produces zero velocities, giving the
driver one consistent phase-space interface. A topology file stores every
atom identity field, both 1–4 scales, all six connectivity collections,
fixed-distance constraints, and rigid-water geometry. Empty collections are
explicit zero-count sections.

Writers use 17 significant decimal digits for binary64 round trips. Readers
validate the version, section order, counts, record indices, and terminators;
the `md_topology` constructor remains responsible for semantic validation such
as index ranges, repeated atoms, positive distances, and non-overlapping rigid
waters. `md_driver%new_from_files` additionally verifies coordinate/topology
atom counts before constructing the system, whose normal setup resolves every
atom type against the force field.

## Trajectory and checkpoint contract

The native trajectory is a versioned formatted-text stream. Every frame stores

- absolute step and time;
- the full `3 x 3` box matrix;
- positions and velocities in Cartesian coordinates;
- decomposed energies, temperature and scalar pressure;
- pressure units and completeness;
- momentum, volume, and kinetic, virial and pressure tensors.

Numbers use 17 significant decimal digits for binary64 round trips. The writer
flushes every frame, and the matching reader validates record names, atom
indices, version and frame terminators. A new run replaces its target file;
append-mode trajectories are not yet supported.

The version-1 checkpoint stores atom count, absolute step, time, timestep, box,
positions and velocities. Topology and force-field data remain caller-owned;
the restart constructor verifies the atom count, reloads the force field, and
rebuilds forces and neighbor lists. This keeps the state file portable and
avoids serializing compiler-specific derived types.

The checkpoint currently omits topology/force-field fingerprints and stochastic
random-stream state. Deterministic velocity-Verlet and constrained runs restart
reproducibly. A Langevin configuration can be restored, but exact continuation
of its random sequence requires a future checkpoint version.

## Validation

The test executable checks both unit systems and their Coulomb constants, all
bonded parameter records, case-insensitive type lookup, Lorentz–Berthelot
mixing, topology storage and connectivity, exclusions, independently scaled
1–4 Lennard-Jones and Coulomb interactions, Cartesian finite-difference
gradients of bonded and electrostatic energies, closed-form shifted nonbonded
forces and potentials, cell-list pairs against brute-force pairs, deterministic
pair order and rebuild thresholds, many-particle neighbor-list forces and
energies against an all-pairs reference, every energy component, Newton's third
law, minimum-image equivalence, one independently emulated velocity-Verlet
step with unlike masses and types, bounded energy drift, momentum conservation,
periodic position bounds, steepest-descent and conjugate-gradient convergence
to independently known harmonic-bond minima, driver minimization delegation,
known Park–Miller outputs, reproducible Gaussian and velocity samples, exact
temperature and zero-momentum initialization, an independently reproduced
forced BAOAB step, long-run Langevin kinetic statistics, thermal driver
delegation, mass-weighted SHAKE and momentum-preserving RATTLE projections,
constrained degrees of freedom and thermal initialization, periodic rigid-water
projection, triclinic transforms and closest images against brute lattice
enumeration, triclinic cell lists against brute pairs, force invariance under
lattice translations, constraints across tilted boundaries, closed-form pair
and ideal-gas pressures, all bonded virial components against affine energy
derivatives, long constrained trajectories, constrained driver delegation, and
versioned trajectory round trips including tensors and triclinic boxes,
full-precision checkpoint continuation against an uninterrupted trajectory,
absolute progress restoration, full native topology and coordinate round
trips, position-only velocity defaults, file-driven driver construction, and
PME energy against independently summed Ewald modes, reciprocal Cartesian and
affine virial gradients, self/background and scaled 1–4 corrections,
deterministic Monte Carlo volume proposals and acceptance decisions, triclinic
scaling, rejection rollback, cutoff-safe moves, NPT driver scheduling,
radix-2 and reference-DFT round trips, zero-mode normalization, serial and
four-thread OpenMP executions of the full suite, file-driven driver
construction, and repeated lifecycle use.

## Implementation phases

| Phase | Scope | Status |
| --- | --- | --- |
| 1A | Explicit units; topology/force-field/state separation | Complete |
| 1B | Harmonic bonds and angles; periodic proper and improper torsions; exclusions and scaled 1–4 interactions | Complete |
| 1C | Charges, direct Coulomb/reference electrostatics and energy decomposition | Complete |
| 1D | Verlet neighbour list and cell list with deterministic rebuilds | Complete |
| 2A | Steepest-descent and conjugate-gradient minimization | Complete |
| 2B | Velocity generation and Langevin integration | Complete |
| 2C | SHAKE/RATTLE and SETTLE-style rigid-water constraints | Complete |
| 2D | Triclinic periodic boxes | Complete |
| 3A | Virial and pressure observables | Complete |
| 3B | Trajectories and portable checkpoints | Complete |
| 3C | Coordinate and topology readers | Complete |
| 3D | Particle-mesh Ewald electrostatics | Complete |
| 4A | Langevin NPT and isotropic Monte Carlo barostat | Complete |
| 4B | Deterministic OpenMP pairs and internal radix-2 FFT | Complete |
| 4C | Accelerator backends | In progress: MLX reciprocal PME mesh |

## Deferred extensions

External trajectory formats, distributed execution, complete on-device force
evaluation, and external vendor FFT libraries remain deferred. External package topology
readers are outside the project scope; native coordinate, topology,
force-field, trajectory, and checkpoint formats are the supported
interoperability boundary.
Physics additions belong in domain modules; selection and sequencing belong in
drivers; file-format adapters and user-interface parsing belong above the
domain.
