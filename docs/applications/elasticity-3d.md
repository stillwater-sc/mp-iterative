# 3D elasticity: a loaded, porous cantilever

![How the solution takes shape](../img/applications/elasticity_3d.png)

**Solvers:** CG with Jacobi, block-Jacobi and SSOR. **Status:** working prototype; the full application is tracked in
[#57](https://github.com/stillwater-sc/mp-iterative/issues/57).

## What

A beam is clamped at one end and pulled down at the other. Spherical pores of a material 1000 times softer run through it, as in printed lattices or bone. Trilinear finite elements give three displacements per node and up to 81 entries per row.

## Why a Krylov method

Three unknowns per node and 81 entries per row make direct factors enormous, and topology optimization solves this system hundreds of times with changing material. CG with a cheap preconditioner is the workhorse.

## How

CG with the diagonal preconditioner: 109 iterations. CGS and TFQMR never converge on it, though the matrix is SPD: a useful warning that more general does not mean more robust.

## How the solution evolves

The load is applied at the tip and the clamp is at the root. CG has to carry the information along the whole beam before it can bend: at iteration 7 almost nothing has moved, at 22 the tip starts, at 55 the shape is right to 0.2%. The residual meanwhile is still 0.9. For this problem the residual norm is a poor stopping test.

## Convergence

![Error and residual against iteration for five number types](../img/applications/elasticity_3d_convergence.png)

- **The residual first goes the wrong way.** It climbs to 7.5 at iteration 43, while the load travels down the beam. The error, which is
  what CG works on (in the energy norm), falls all along. At iteration 55 the residual is 0.9 and the error 0.2%.
- **After that it is the other way round for low precision**: the floors lie high, 7.6e-4 for `float`, because every one of the 81-term
  row sums is rounded.
- **CG's own residual keeps falling** (dashed). In `float` it says 3e-10 at the end, where the truth is 7.6e-4.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Long row sums.** 81 products per row, many of which cancel. Accumulation error is a first-order effect, so this is the quire's best case among the ten.
- **Bending is a small difference.** Tip deflection scales with $(L/h)^3$: large nodal forces nearly cancel to leave a small load.
- **Locking.** As Poisson's ratio approaches 0.5 the volumetric stiffness grows without bound, and $\kappa$ with it.
- **Soft inclusions** add material contrast.

## What each number type achieves

2,646 unknowns, 168,948 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 8.1e-04 | 7.6e-04 | 2.4e-04 |
| `posit<32,2>` | not reached | 1.4e-04 | 1.4e-04 | 1.3e-05 |
| `bposit<32,6,5>` | not reached | 4.3e-04 | 3.3e-04 | 6.3e-05 |
| `takum<32>` | not reached | 2.4e-04 | 2.4e-04 | n/a |
| `takum_log<32>` | not reached | 2.9e-04 | 2.9e-04 | n/a |
| `lns<32,23>` | not reached | 7.9e-04 | 7.6e-04 | n/a |
| `cfloat<40,8>` | not reached | 1.5e-06 | 1.5e-06 | 3.7e-07 |
| `posit<40,2>` | not reached | 3.4e-07 | 3.4e-07 | 4.0e-08 |
| `bposit<40,6,5>` | not reached | 1.1e-06 | 1.1e-06 | 1.7e-07 |
| `takum<40>` | not reached | 5.6e-07 | 5.6e-07 | n/a |
| `takum_log<40>` | not reached | 8.4e-07 | 8.4e-07 | n/a |
| `lns<40,31>` | not reached | 2.7e-06 | 2.4e-06 | n/a |
| `cfloat<48,11>` | not reached | 9.6e-08 | 9.6e-08 | 1.5e-08 |
| `posit<48,2>` | 110 | 8.1e-09 | 2.2e-09 | 1.7e-09 |
| `bposit<48,6,5>` | 110 | 8.6e-09 | 6.5e-09 | 5.3e-09 |
| `takum<48>` | 110 | 8.0e-09 | 4.3e-09 | n/a |
| `takum_log<48>` | 110 | 7.8e-09 | 3.9e-09 | n/a |
| `lns<48,36>` | not reached | 3.4e-08 | 3.4e-08 | n/a |
| `posit<56,2>` | 109 | 8.9e-09 | 7.7e-12 | 7.2e-12 |
| `bposit<56,6,5>` | 109 | 7.9e-09 | 2.5e-11 | 2.5e-11 |
| `takum<56>` | 109 | 8.9e-09 | 1.8e-11 | n/a |
| `double` | 109 | 7.7e-09 | 1.8e-12 | 1.8e-12 |

"n/a": Universal has no exact accumulator for that type. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

- `posit<48,2>` finishes in 110 iterations against double's 109. `cfloat<48,11>`, equally wide, does not reach the tolerance within three times as many: it stalls at 9.6e-8.
- With a quire the residual floor falls 11 times for `posit<32,2>`, 9 times for `posit<40,2>`, and 7 times for `cfloat<48,11>`.
- `posit<24,2>` inside double refinement converges in 395 inner iterations; 20 bits do not.

Iterations when only a part of the solve is in low precision, against 109 for double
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
| `posit<20,2>` | fails |
| `bposit<20,6,5>` | fails |
| `takum<20>` | fails |
| `lns<20,13>` | fails |
| `posit<24,2>` | 395 |
| `bposit<24,6,5>` | fails |
| `takum<24>` | fails |
| `takum_log<24>` | fails |
| `lns<24,15>` | fails |
| `posit<32,2>` | 256 |
| `float` | 273 |

**Hardware candidate:** An 81-term exact dot-product unit, the strongest case for a hardware quire here. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 2,646 | 109 | 40.6 M | 3 s | 3 s | 11 s |
| 18,252 | 215 | 612.6 M | 38 s | 38 s | 3 min |
| 135,000 | 426 | 9.5 G | 10 min | 10 min | 42 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe elasticity_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine elasticity_3d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ elasticity_3d
```

## Questions to explore

- **Patch test**: assembly.
- **Slender beam against beam theory**: discretization.
- **Poisson's ratio 0.3 to 0.4999**: locking.
- **Naive, FMA and quire at each width**: accumulation error.
- **`posit<48,2>` against `cfloat<48,11>`**: fraction bits at equal width.

Next: [3D pressure projection: a rising plume, thousands of solves](pressure-projection-3d.md)
