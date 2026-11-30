# Mixed-precision validation policy

The double-precision CPU implementation is the scientific reference. An accelerated backend may use
`real32` and `complex(real32)` for bulk force and mesh work, but the following state remains `real64`:

- positions and velocities held by the integrator;
- constraint geometry and SHAKE/RATTLE decisions;
- timestep, thermostat and barostat decisions;
- reported energies, virials and thermodynamic accumulations after collection;
- trajectory and checkpoint data.

## Force-evaluation contract

Every accelerated force backend is compared with the CPU reference at the same physical state. The
normalized errors must not exceed:

| quantity | limit |
| --- | ---: |
| force L2 norm | `2e-4` |
| largest force component | `5e-4` |
| potential energy | `1e-4` |
| virial L2 norm | `2e-4` |
| net-force change | `2e-6` |

Relative errors use the reference norm with a floor of one in the force-field unit system. This makes the
criterion an absolute limit when a reference quantity is near zero. Tests include direct-space and PME
forces, nonzero charges, and positions that are not exactly representable in `real32`.

## Trajectory contract

The accelerated force path must add no more than `5e-5` relative total-energy drift to a 2,000-step NVE
reference run. Momentum must remain conserved, and its final temperature may differ from the reference by
no more than `5e-3` on the same normalized scale. The absolute momentum change must remain below `5e-8`;
this separately accounts for cancellation lost when particle forces are rounded. Constraint distances and
tangent velocities remain under `5e-10`, because the constraint solver stays in double precision.

Long trajectories are not compared coordinate by coordinate. Molecular dynamics is chaotic; conserved
quantities and ensemble statistics are the meaningful checks. NVT and NPT validation will compare sampled
temperature, pressure and volume distributions once an accelerated backend can run complete trajectories.

## Boundary proxy and MLX validation

The general tests use a boundary proxy: accelerator inputs and outputs are rounded through `real32`, while
the existing force calculation remains the double-precision oracle. The proxy tests the storage boundary,
double-precision integration and constraints, and establishes the metric implementation. It remains a lower
bound on accelerator error rather than evidence that an implementation is acceptable.

The optional MLX build adds a real end-to-end reciprocal PME comparison. It evaluates the same charged,
triclinic state through the CPU and MLX backends and applies every force-evaluation limit above before the
probe succeeds. NVE, thermal and constraint proxy tests continue to protect the integration boundary until
all force kernels can execute through an accelerated backend.
