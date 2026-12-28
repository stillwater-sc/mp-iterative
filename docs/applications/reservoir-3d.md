# 3D reservoir: pressure in layered, channelled rock

![How the solution takes shape](../img/applications/reservoir_3d.png)

**Solvers:** CG with IC(0); BiCGSTAB as a cross-check. **Status:** working prototype; the full application is tracked in
[#56](https://github.com/stillwater-sc/mp-iterative/issues/56).

## What

Water is injected into one well and pushes oil toward four producers. The pressure obeys Darcy's law, $-\nabla\cdot(K\nabla p)=q$, with a permeability $K$ that varies by some ten orders of magnitude: sand channels, tight layers, and a shale barrier with one hole in it.

## Why a Krylov method

This is where direct solvers give out. On a 3D grid with $n$ cells a sparse Cholesky factor takes $O(n^{4/3})$ memory and $O(n^2)$ work. An industrial model has $10^6$ to $10^8$ cells and needs a new pressure every time step. CG needs five vectors and the matrix.

## How

CG with an incomplete Cholesky preconditioner, IC(0): the Cholesky factor kept only where $A$ already has entries. It takes 134 iterations at $16^3$. Without it, CG has not converged after 3000 iterations, and its small residual hides a 23% error.

## How the solution evolves

The isobars first grow around the injector above the shale. The region below the barrier stays wrong until about iteration 69, when CG finds the small eigenvalue belonging to the hole in the shale. That is a plateau made visible.

## Convergence

![Error and residual against iteration for five number types](../img/applications/reservoir_3d_convergence.png)

- **The residual is quick to flatter.** After 3 iterations it is below 1e-2, and the error is still 92%. At iteration 35 the residual is
  1.5e-3 and the error 41%: that is the region below the shale. Look at the left graph, not the right.
- **The gap stays.** At its floor `float` has a residual of 2e-6 and an error of 1e-4; `posit<32,2>` does only twice as well in the error,
  though its residual is 13 times lower.
- **From 32 bits up, precision costs no iterations here**, IC(0) included: these five types fall together until each reaches its floor.
  In 16 bits IC(0) does cost iterations, as shown under the mixed-precision opportunities below.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **The residual lies.** Unpreconditioned CG reports a relative residual of 1.9e-6 with a forward error of 0.23: the poorly connected region below the shale is simply wrong, and hardly shows in $\|b-Ax\|$.
- **Coefficients over ten decades**, so the format needs dynamic range as well as precision.
- **A few tiny eigenvalues**, one per nearly isolated region, cause long plateaus until CG resolves them.
- **The incomplete factorization can break down** when rounding makes a pivot zero or negative: in `posit<8,2>` it does.

## What each number type achieves

4,096 unknowns, 27,136 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-06 | 1.7e-06 | 3.6e-07 |
| `posit<32,2>` | not reached | 1.7e-07 | 1.7e-07 | 9.9e-08 |
| `bposit<32,6,5>` | not reached | 7.0e-07 | 7.0e-07 | 2.1e-07 |
| `takum<32>` | not reached | 3.5e-07 | 3.5e-07 | n/a |
| `takum_log<32>` | not reached | 2.2e-07 | 2.2e-07 | n/a |
| `lns<32,23>` | not reached | 1.2e-06 | 1.2e-06 | n/a |
| `cfloat<40,8>` | 138 | 5.7e-09 | 5.7e-09 | 6.9e-09 |
| `posit<40,2>` | 136 | 6.5e-09 | 6.7e-10 | 6.4e-10 |
| `bposit<40,6,5>` | 137 | 7.5e-09 | 4.6e-09 | 4.6e-09 |
| `takum<40>` | 136 | 8.4e-09 | 1.2e-09 | n/a |
| `takum_log<40>` | 136 | 9.6e-09 | 1.1e-09 | n/a |
| `lns<40,31>` | 138 | 6.0e-09 | 6.0e-09 | n/a |
| `cfloat<48,11>` | 136 | 8.7e-09 | 3.0e-10 | 2.8e-10 |
| `posit<48,2>` | 135 | 9.9e-09 | 3.1e-12 | 3.3e-12 |
| `bposit<48,6,5>` | 135 | 8.8e-09 | 2.2e-11 | 2.2e-11 |
| `takum<48>` | 136 | 5.9e-09 | 5.3e-12 | n/a |
| `takum_log<48>` | 136 | 5.3e-09 | 4.6e-12 | n/a |
| `lns<48,36>` | 136 | 9.4e-09 | 3.9e-10 | n/a |
| `posit<56,2>` | 134 | 8.0e-09 | 1.0e-14 | 1.1e-14 |
| `bposit<56,6,5>` | 134 | 9.1e-09 | 7.0e-14 | 1.6e-14 |
| `takum<56>` | 135 | 5.9e-09 | 2.1e-14 | n/a |
| `double` | 134 | 8.1e-09 | 2.0e-15 | 6.5e-16 |

"n/a": Universal has no exact accumulator for that type. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

- IC(0) in 16-bit IEEE costs 164 iterations against 134; `posit<16,2>` costs 189, `posit<20,2>` 149 and `posit<12,2>` 217. The logarithmic takum is the best 16-bit format here, with 158.
- `posit<48,2>` matches double at the tolerance, 135 iterations against 134, and so does `cfloat<48,11>`.
- Scaling the matrix symmetrically by its diagonal should bring entries to where posits are most precise. That has to be measured.

Iterations when only a part of the solve is in low precision, against 134 for double
throughout. "Fails" means not within five times that.

| type | preconditioner only | whole solve, refined in double |
|---|---|---|
| `posit<8,2>` | fails | fails |
| `posit<12,2>` | 217 | fails |
| `bposit<12,6,2>` | 223 | fails |
| `takum<12>` | fails | fails |
| `takum_log<12>` | fails | fails |
| `lns<12,6>` | 285 | fails |
| `cfloat<16,5>` | 164 | fails |
| `posit<16,2>` | 189 | fails |
| `bposit<16,6,5>` | 197 | fails |
| `takum<16>` | 193 | fails |
| `takum_log<16>` | 158 | fails |
| `lns<16,10>` | 298 | fails |
| `posit<20,2>` | 149 | fails |
| `bposit<20,6,5>` | 156 | fails |
| `takum<20>` | 151 | fails |
| `lns<20,13>` | 149 | fails |
| `posit<24,2>` | 138 | 270 |
| `bposit<24,6,5>` | 142 | fails |
| `takum<24>` | 143 | fails |
| `takum_log<24>` | 142 | 275 |
| `lns<24,15>` | 145 | fails |
| `posit<32,2>` | 137 | 225 |
| `float` | 138 | 227 |

**Hardware candidate:** A 16- to 20-bit IC(0) engine, which holds half of the matrix traffic, under a 48-bit outer CG. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 4,096 | 134 | 22.2 M | 1 s | 2 s | 4 s |
| 32,768 | 542 | 732.6 M | 48 s | 49 s | 2 min |
| 262,144 | 680 | 7.4 G | 8 min | 8 min | 20 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe reservoir_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine reservoir_3d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ reservoir_3d
```

## Questions to explore

- **Homogeneous rock**: baseline.
- **Contrast 1e2 to 1e12**: dynamic range.
- **Shale with and without the hole**: isolated small eigenvalue.
- **IC(0) in 8 to 32 bits**: preconditioner precision.
- **SPE10 model 2 (public benchmark), a layer block**: real geology.

Next: [3D elasticity: a loaded, porous cantilever](elasticity-3d.md)
