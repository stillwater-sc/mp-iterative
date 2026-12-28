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
| `bposit<32,6,5>` | not reached | 8.6e-05 | 8.6e-05 | 1.3e-05 |
| `takum<32>` | not reached | 2.9e-05 | 2.9e-05 | n/a |
| `takum_log<32>` | not reached | 3.0e-05 | 3.0e-05 | n/a |
| `lns<32,23>` | not reached | 1.4e-04 | 1.4e-04 | n/a |
| `cfloat<40,8>` | not reached | 6.6e-07 | 6.6e-07 | 9.4e-08 |
| `posit<40,2>` | not reached | 5.8e-08 | 5.8e-08 | 1.2e-08 |
| `bposit<40,6,5>` | not reached | 3.0e-07 | 3.0e-07 | 4.6e-08 |
| `takum<40>` | not reached | 8.9e-08 | 8.9e-08 | n/a |
| `takum_log<40>` | not reached | 1.0e-07 | 1.0e-07 | n/a |
| `lns<40,31>` | not reached | 2.4e-07 | 2.4e-07 | n/a |
| `cfloat<48,11>` | 340 | 8.7e-09 | 8.7e-09 | 8.1e-09 |
| `posit<48,2>` | 338 | 8.4e-09 | 4.3e-10 | 4.2e-10 |
| `bposit<48,6,5>` | 338 | 9.1e-09 | 3.3e-09 | 3.4e-09 |
| `takum<48>` | 338 | 8.4e-09 | 6.8e-10 | n/a |
| `takum_log<48>` | 338 | 8.4e-09 | 7.4e-10 | n/a |
| `lns<48,36>` | 340 | 8.7e-09 | 8.7e-09 | n/a |
| `posit<56,2>` | 338 | 8.4e-09 | 1.7e-12 | 1.7e-12 |
| `bposit<56,6,5>` | 338 | 8.4e-09 | 1.3e-11 | 1.3e-11 |
| `takum<56>` | 338 | 8.4e-09 | 1.6e-12 | n/a |
| `double` | 338 | 8.4e-09 | 2.9e-13 | 1.0e-13 |

"n/a": Universal has no exact accumulator for that type. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

- This is the clearest quire demonstration at 40 bits: `posit<40,2>` stalls at 5.8e-8 with ordinary accumulation, and with a quire it stops after 342 iterations at 1.25e-8, just above the tolerance.
- At 48 bits both formats finish in double's iteration count, and `posit<48,2>` can go 20 times lower than `cfloat<48,11>`.

Iterations when only a part of the solve is in low precision, against 338 for double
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
| `posit<24,2>` | 750 |
| `bposit<24,6,5>` | 676 |
| `takum<24>` | 711 |
| `takum_log<24>` | 765 |
| `lns<24,15>` | 698 |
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
