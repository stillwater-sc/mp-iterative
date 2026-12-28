# 2D heat sink: conjugate gradients from scratch

![How the solution takes shape](../img/applications/heat_sink_2d.png)

**Solvers:** CG (with steepest descent, Jacobi and SOR as the foils). **Status:** working prototype; the full application is tracked in
[#54](https://github.com/stillwater-sc/mp-iterative/issues/54).

## What

A hot chip sits under a thermal interface layer, a copper base and a row of copper fins in still air. Two hot spots in the die produce heat; the fin tips are held at ambient. We want the steady temperature: $-\nabla\cdot(k\nabla T)=q$. A finite-volume grid turns this into a symmetric positive definite (SPD) system with five entries per row.

## Why a Krylov method

This is the gentle start. In 2D a sparse direct solver is perfectly good, so nobody *needs* a Krylov method here. What the problem teaches is why CG beats the stationary methods already in this repository. One sweep of Jacobi or Gauss-Seidel moves information one cell; so does one CG iteration. But CG combines everything it has seen so far in the best possible way, and needs about $\sqrt{\kappa}$ iterations where Jacobi needs about $\kappa$.

## How

CG minimizes the energy norm of the error over the growing space $\mathrm{span}\{b, Ab, A^2b, \dots\}$, with a three-term recurrence that stores four vectors. Without a preconditioner, CG misses $10^{-8}$ within 3000 iterations. With the diagonal (Jacobi) preconditioner it takes 338.

## How the solution evolves

Heat enters at the two hot spots and spreads one cell per iteration. At iteration 22 the die is only half warm. The plateau across the copper forms between iterations 22 and 69; after that CG only polishes. The residual *rises* above 1 on the way: CG minimizes the energy norm of the error, not the residual.

## Where the numerics get hard

- **Conductivity jumps.** $k$ runs from 0.026 W/mK (air) to 400 (copper), a contrast of 15,000. The matrix entries inherit it, and so does the condition number.
- **Small sums of large terms.** In copper the temperature is almost flat, so $Ax$ subtracts nearly equal numbers. The rounding error of $Ax$ is relative to $\|A\|\|x\|$, not to $\|b\|$, and it sets the lowest residual a type can reach.
- **Lost conjugacy.** Rounding makes the search directions drift from $A$-conjugate, and CG spends extra iterations repairing the damage.

## What each number type achieves

2,304 unknowns, 11,328 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-04 | 1.7e-04 | 2.7e-05 |
| `posit<32,2>` | not reached | 1.3e-05 | 1.3e-05 | 2.7e-06 |
| `cfloat<40,8>` | not reached | 6.6e-07 | 6.6e-07 | 9.4e-08 |
| `posit<40,2>` | not reached | 5.8e-08 | 5.8e-08 | 1.2e-08 |
| `cfloat<48,11>` | 340 | 8.7e-09 | 8.7e-09 | 8.1e-09 |
| `posit<48,2>` | 338 | 8.4e-09 | 4.3e-10 | 4.2e-10 |
| `posit<56,2>` | 338 | 8.4e-09 | 1.7e-12 | 1.7e-12 |
| `double` | 338 | 8.4e-09 | 2.9e-13 | 1.0e-13 |

## Mixed-precision opportunities

- This is the clearest quire demonstration at 40 bits: `posit<40,2>` stalls at 5.8e-8 with ordinary accumulation, and with a quire it stops after 342 iterations at 1.25e-8, just above the tolerance.
- At 48 bits both formats finish in double's iteration count, and `posit<48,2>` can go 20 times lower than `cfloat<48,11>`.

Iterations when only a part of the solve is in low precision, against 338 for double
throughout. "Fails" means not within five times that.

| type | whole solve, refined in double |
|---|---|
| `posit<8,2>` | fails |
| `posit<12,2>` | fails |
| `posit<16,2>` | fails |
| `cfloat<16,5>` | fails |
| `posit<20,2>` | fails |
| `posit<24,2>` | 750 |
| `posit<32,2>` | 615 |
| `float` | 588 |

**Hardware candidate:** A 5-term fused dot product (or a small quire) in 40-bit posit feeding a 48-bit vector unit. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 2,304 | 338 | 17.8 M | 1 s | 1 s | 4 s |
| 9,216 | 680 | 143.6 M | 9 s | 9 s | 29 s |
| 36,864 | 1,418 | 1.2 G | 75 s | 74 s | 4 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe heat_sink_2d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine heat_sink_2d
```

## Questions to explore

- **Uniform conductivity**: baseline, known solution.
- **Contrast sweep 1 to 1e6**: conditioning from the material alone.
- **Jacobi, SOR, steepest descent, CG**: why Krylov.
- **Naive, FMA and quire at 32, 40 and 48 bits**: accumulation error in $Ax$.
- **Grid 48², 96², 192²**: cost model.

Next: [2D recirculating flow: the nonsymmetric solver bake-off](double-glazing-2d.md)
