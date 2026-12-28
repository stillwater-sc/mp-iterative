# 2D recirculating flow: the nonsymmetric solver bake-off

![How the solution takes shape](../img/applications/double_glazing_2d.png)

**Solvers:** GMRES(m), BiCG, CGS, BiCGSTAB, BiCGSTAB(ell), IDR(s), QMR, TFQMR. **Status:** working prototype; the full application is tracked in
[#55](https://github.com/stillwater-sc/mp-iterative/issues/55).

## What

Air between two window panes circulates and carries heat from the warm pane to the cold one: $-\varepsilon\nabla^2u + \mathbf{w}\cdot\nabla u = 0$ with a rotating wind $\mathbf{w}$ and $\varepsilon = 1/200$. This is the classic "double glazing" test. Upwind differences keep the solution free of wiggles and make the matrix nonsymmetric.

## Why a Krylov method

Once the matrix is not symmetric, CG no longer works: run on this system it diverges. There is no method that is both optimal and short-recurrence (the Faber-Manteuffel theorem), so eight different compromises exist. This second 2D problem puts all of them on one picture you can still look at.

## How

GMRES keeps every direction and minimizes the residual, at growing cost, so it is restarted. BiCG, CGS and QMR use a second, "shadow" sequence and give up optimality. BiCGSTAB, BiCGSTAB(ell), IDR(s) and TFQMR smooth or stabilize that idea. With ILU(0) all eight reach $10^{-8}$ in double (10 cycles of BiCGSTAB(4), 45 iterations of BiCGSTAB, 150 of GMRES(30)). Without it, GMRES(30), BiCG, CGS, QMR and TFQMR all fail within 3000 iterations, while BiCGSTAB takes 500.

## How the solution evolves

At iteration 1 only the hot wall is warm. By iteration 9 GMRES has carried heat around the outside of the vortex; the well-mixed centre fills in last, between iterations 28 and 69.

## Where the numerics get hard

- **Nonnormality.** Eigenvalues no longer predict convergence; transient growth does.
- **Restart stagnation.** GMRES(30) forgets its past every 30 steps.
- **Irregular residuals.** BiCG and CGS residuals jump by orders of magnitude, and each peak leaves rounding error of its own size behind.
- **Near-breakdowns.** The scalars $\rho$ and $\omega$ are dot products that can come close to zero; their *relative* accuracy decides the next step.
- **Loss of orthogonality** in GMRES's modified Gram-Schmidt.

## What each number type achieves

2,304 unknowns, 11,328 matrix entries, `gmres`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.1e-06 | 1.1e-06 | 6.9e-07 |
| `posit<32,2>` | not reached | 1.1e-07 | 1.1e-07 | 4.8e-08 |
| `cfloat<40,8>` | 152 | 6.3e-09 | 5.2e-09 | 2.6e-09 |
| `posit<40,2>` | 149 | 9.9e-09 | 4.3e-10 | 1.9e-10 |
| `cfloat<48,11>` | 150 | 6.8e-09 | 1.8e-10 | 8.4e-11 |
| `posit<48,2>` | 150 | 6.8e-09 | 1.8e-12 | 7.1e-13 |
| `posit<56,2>` | 150 | 6.8e-09 | 7.4e-15 | 2.9e-15 |
| `double` | 150 | 6.8e-09 | 2.3e-15 | 8.8e-16 |

## Mixed-precision opportunities

- The preconditioner tolerates very low precision: ILU(0) factored and applied in `posit<12,2>` costs 186 iterations instead of 150, and in 16 bits 150 to 153. Even `posit<8,2>` converges, in 567.
- The whole solve can run in `posit<20,2>` inside a double refinement loop: 213 inner iterations.
- In 40 bits both formats finish in double's iteration count, and `posit<40,2>` reaches a residual 12 times lower than `cfloat<40,8>`.

Iterations when only a part of the solve is in low precision, against 150 for double
throughout. "Fails" means not within five times that.

| type | preconditioner only | whole solve, refined in double |
|---|---|---|
| `posit<8,2>` | 567 | fails |
| `posit<12,2>` | 186 | fails |
| `posit<16,2>` | 153 | fails |
| `cfloat<16,5>` | 150 | fails |
| `posit<20,2>` | 145 | 213 |
| `posit<24,2>` | 150 | 148 |
| `posit<32,2>` | 150 | 124 |
| `float` | 150 | 124 |

**Hardware candidate:** A 12-bit triangular-solve engine beside a 40-bit posit orthogonalization unit with an exact accumulator. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 2,304 | 150 | 30.6 M | 2 s | 2 s | 5 s |
| 9,216 | 661 | 540.9 M | 35 s | 35 s | 90 s |
| 36,864 | 5,560 | 18.2 G | 19 min | 20 min | 51 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe double_glazing_2d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine double_glazing_2d
```

## Questions to explore

- **Peclet sweep, eps = 1/10 to 1/2000**: growing nonnormality.
- **Eight solvers, with and without ILU(0)**: robustness.
- **GMRES(m), m = 5 to 100**: restart against storage.
- **Dots naive or in a quire, for BiCG and CGS**: near-breakdowns.
- **ILU(0) in 8 to 24 bits**: preconditioner precision.

Next: [3D reservoir: pressure in layered, channelled rock](reservoir-3d.md)
