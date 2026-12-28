# 3D pressure projection: a rising plume, thousands of solves

![How the solution takes shape](../img/applications/pressure_projection_3d.png)

**Solver:** CG with Jacobi, from a zero first guess. **Status:** working prototype. SSOR, multigrid and warm starts are planned for
the full application, tracked in
[#58](https://github.com/stillwater-sc/mp-iterative/issues/58).

## What

Every time step of an incompressible flow or smoke simulation ends with a projection: solve $\nabla^2p=\nabla\cdot\mathbf{u}^*$ and subtract the gradient so that no fluid is created. The box is closed, so the pressure is only defined up to a constant and the matrix is singular.

## Why a Krylov method

The projection typically dominates the run time of such a code, and runs once or more per step for thousands of steps. The previous pressure is an excellent first guess, which an iterative method can use and a direct method cannot. This is the *performance* application of the ten.

## How

CG works on a singular system as long as $b$ stays orthogonal to the null space, here the constant vector. It takes 79 iterations from zero. Visual effects stop at 1e-3, engineering at 1e-6.

## How the solution evolves

Pressure builds above the plume's head (blue) and drops below it (red). The two lobes start as spots at the source at iteration 1 and reach the walls by iteration 35.

## Convergence

![Error and residual against iteration for five number types](../img/applications/pressure_projection_3d_convergence.png)

- **More iterations make it worse.** This matrix is singular. Every type reaches its best answer and then loses it: double from an error of
  5e-16 at iteration 125 to 5e-9 later on, `posit<48,2>` from 3e-13 to 8e-8, `float` from 2e-7 to 5e-4.
- **The lower the precision, the earlier the loss starts**: after about 110 iterations in `float`, 140 in double.
- **It is not a floor, so no better type removes it.** Stop at the tolerance, which double meets at iteration 79, or take the mean out of the residual
  now and then, the usual remedy, which the prototype does not try.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Drift along the null space.** In exact arithmetic the constant component of the iterate never changes. Rounding feeds it in every iteration, and nothing in CG takes it out.
- **Compatibility.** $\sum b_i=0$ holds only to rounding, so past some point the system has no solution.
- **Over-solving hurts.** Run to 2.5 times the iterations needed, double still sits at 2.5e-9, where the nonsingular problems reach 1e-12 or less. At three times the iterations `float` is at 1.7e-3, and `posit<24,2>` with a quire has broken down.
- **Error accumulates over time steps**, as divergence that never leaves.

## What each number type achieves

4,096 unknowns, 27,136 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-03 | 1.7e-03 | 9.2e-07 |
| `posit<32,2>` | not reached | 2.8e-02 | 2.7e-05 | 5.5e-08 |
| `bposit<32,6,5>` | not reached | 9.2e-06 | 9.1e-06 | 4.4e-07 |
| `takum<32>` | not reached | 5.7e-04 | 1.9e-06 | n/a |
| `takum_log<32>` | not reached | 1.5e-06 | 1.5e-06 | n/a |
| `lns<32,23>` | not reached | 3.5e-06 | 3.5e-06 | n/a |
| `cfloat<40,8>` | 82 | 8.2e-09 | 8.2e-09 | 7.9e-09 |
| `posit<40,2>` | 79 | 8.9e-09 | 8.9e-09 | 8.3e-09 |
| `bposit<40,6,5>` | 80 | 7.8e-09 | 7.8e-09 | 7.1e-09 |
| `takum<40>` | 79 | 9.6e-09 | 9.6e-09 | n/a |
| `takum_log<40>` | 79 | 9.8e-09 | 6.8e-09 | n/a |
| `lns<40,31>` | 81 | 8.4e-09 | 8.4e-09 | n/a |
| `cfloat<48,11>` | 79 | 8.7e-09 | 1.5e-09 | 8.1e-09 |
| `posit<48,2>` | 79 | 8.0e-09 | 8.0e-09 | 8.0e-09 |
| `bposit<48,6,5>` | 79 | 8.2e-09 | 8.2e-09 | 8.0e-09 |
| `takum<48>` | 79 | 8.3e-09 | 8.3e-09 | n/a |
| `takum_log<48>` | 79 | 8.2e-09 | 1.1e-10 | n/a |
| `lns<48,36>` | 79 | 8.8e-09 | 1.6e-09 | n/a |
| `posit<56,2>` | 79 | 8.0e-09 | 6.2e-09 | 8.0e-09 |
| `bposit<56,6,5>` | 79 | 8.0e-09 | 2.7e-09 | 8.0e-09 |
| `takum<56>` | 79 | 8.0e-09 | 8.0e-09 | n/a |
| `double` | 79 | 8.0e-09 | 2.5e-09 | 8.0e-09 |

"n/a": Universal has no exact accumulator for that type. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

- The most aggressive candidate of the ten: refinement around `posit<20,2>` converges to 1e-8 in 153 inner iterations, and practical tolerances are 1e-3 to 1e-6.
- The quire matters more here than on any other problem: at three times double's iterations `float` holds 9.2e-7 with exact accumulation against 1.7e-3 without, and `posit<32,2>` 5.5e-8 against 2.8e-2.
- All values are of order one and the matrix entries are small integers, so the matrix can be stored exactly in 4 bits or not at all.

Iterations when only a part of the solve is in low precision, against 79 for double
throughout. "Fails" means not within five times that.

| type | whole solve, refined in double |
|---|---|
| `posit<8,2>` | fails |
| `posit<12,2>` | fails |
| `bposit<12,6,2>` | fails |
| `takum<12>` | fails |
| `takum_log<12>` | fails |
| `lns<12,6>` | fails |
| `cfloat<16,5>` | fails |
| `posit<16,2>` | fails |
| `bposit<16,6,5>` | fails |
| `takum<16>` | fails |
| `takum_log<16>` | fails |
| `lns<16,10>` | fails |
| `posit<20,2>` | 153 |
| `bposit<20,6,5>` | 176 |
| `takum<20>` | 160 |
| `lns<20,13>` | 155 |
| `posit<24,2>` | 145 |
| `bposit<24,6,5>` | 149 |
| `takum<24>` | 147 |
| `takum_log<24>` | 147 |
| `lns<24,15>` | 151 |
| `posit<32,2>` | 125 |
| `float` | 125 |

**Hardware candidate:** A matrix-free 16- to 20-bit stencil engine with an exact accumulator. Smallest hardware, largest number of solves. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 4,096 | 79 | 8.5 M | < 1 s | < 1 s | 2 s |
| 32,768 | 166 | 144.8 M | 9 s | 9 s | 30 s |
| 262,144 | 345 | 2.4 G | 3 min | 2 min | 9 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe pressure_projection_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine pressure_projection_3d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ pressure_projection_3d
```

## Questions to explore

- **Compatible and slightly incompatible right-hand sides**: null space.
- **Run to 3x the iterations needed**: drift.
- **100 time steps, cold and warm start**: performance.
- **Tolerance 1e-3, 1e-6, 1e-9 in 16 to 48 bits**: application accuracy.
- **Sphere obstacle**: irregular boundary.

Next: [3D Stokes flow: the lid-driven cavity and a saddle point](stokes-3d.md)
