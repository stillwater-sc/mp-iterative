# 3D Stokes flow: the lid-driven cavity and a saddle point

![How the solution takes shape](../img/applications/stokes_3d.png)

**Solvers:** MINRES with a block preconditioner; GMRES and CG as foils. **Status:** working prototype; the full application is tracked in
[#59](https://github.com/stillwater-sc/mp-iterative/issues/59).

## What

Honey in a box whose lid slides sideways: $-\nabla^2\mathbf{u}+\nabla p=0,\ \nabla\cdot\mathbf{u}=0$. The same equations describe the Earth's mantle and flow through pores. Velocities live on cell faces, pressure in cell centres (the MAC grid).

## Why a Krylov method

The matrix is symmetric but *indefinite*, $\begin{pmatrix}L&G\\G^T&0\end{pmatrix}$: a saddle, not a bowl. CG minimizes an energy that no longer has a minimum. Sparse factorizations need pivoting that destroys their sparsity in 3D. MINRES was made for this.

## How

MINRES minimizes the residual with a three-term recurrence. The preconditioner must be SPD: the diagonal of $L$ for the velocities and a scaled identity for the pressure. It takes 150 iterations at $10^3$ cells, 382 at $20^3$ and 934 at $40^3$ with this simple choice; one multigrid cycle on $L$ is the standard cure. CG happens to converge on this small case too, but nothing guarantees it. CGS and TFQMR break down.

## How the solution evolves

Pressure rises where the lid drives fluid into a corner (blue) and falls where it pulls away (red). MINRES has none of it at iteration 1, finds the edges at 9, and grows both into the interior by 69.

## Convergence

![Error and residual against iteration for five number types](../img/applications/stokes_3d_convergence.png)

- **The model case.** All types follow double to within an iteration or two, then level off, `posit<32,2>` 17 times below `float`.
- **MINRES never computes $b-Ax$ on the way.** Its own estimate (dashed) goes on to 2e-10 in both 32-bit types, where the truth is 6e-8 and
  1e-6. The estimate is in the norm of the preconditioner, so it also differs a little from the start.
- **The residual falls almost smoothly.** MINRES never lets it rise in the norm of the preconditioner; in the 2-norm drawn here it goes up by
  a few percent at times.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Indefiniteness.** Eigenvalues lie on both sides of zero, and convergence depends on both intervals.
- **A zero diagonal block**, so there is no pointwise Jacobi or IC(0).
- **Pressure and velocity converge at different rates**: one norm over both hides the slower.
- **The recurrence for the residual norm drifts** from the true residual. MTL5 checks the true one before it stops.
- **The constant pressure is free**, with the same consequences as in the projection problem.

## What each number type achieves

3,700 unknowns, 28,020 matrix entries, `minres`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 2.4e-05 | 1.1e-06 | 7.8e-07 |
| `posit<32,2>` | not reached | 1.3e-04 | 6.4e-08 | 6.8e-08 |
| `bposit<32,6,5>` | not reached | 1.0e-05 | 5.3e-07 | 4.4e-07 |
| `takum<32>` | not reached | 3.7e-05 | 1.2e-07 | 1.1e-07 |
| `takum_log<32>` | not reached | 1.8e-04 | 1.0e-07 | n/a |
| `lns<32,23>` | not reached | 4.7e-05 | 9.3e-07 | n/a |
| `cfloat<40,8>` | 151 | 8.4e-09 | 4.2e-09 | 3.8e-09 |
| `posit<40,2>` | 151 | 7.1e-09 | 2.8e-10 | 2.4e-10 |
| `bposit<40,6,5>` | 151 | 7.3e-09 | 2.1e-09 | 1.9e-09 |
| `takum<40>` | 151 | 7.0e-09 | 5.4e-10 | 4.8e-10 |
| `takum_log<40>` | 151 | 6.9e-09 | 4.6e-10 | n/a |
| `lns<40,31>` | 151 | 8.3e-09 | 3.6e-09 | n/a |
| `cfloat<48,11>` | 151 | 6.7e-09 | 1.4e-10 | 1.3e-10 |
| `posit<48,2>` | 150 | 7.5e-09 | 1.2e-12 | 9.8e-13 |
| `bposit<48,6,5>` | 150 | 7.5e-09 | 9.2e-12 | 6.7e-12 |
| `takum<48>` | 150 | 7.5e-09 | 2.2e-12 | 2.1e-12 |
| `takum_log<48>` | 150 | 7.1e-09 | 1.9e-12 | n/a |
| `lns<48,36>` | 151 | 6.7e-09 | 1.2e-10 | n/a |
| `posit<56,2>` | 150 | 6.5e-09 | 4.6e-15 | 4.0e-15 |
| `bposit<56,6,5>` | 150 | 6.5e-09 | 3.3e-14 | 4.3e-14 |
| `takum<56>` | 150 | 6.5e-09 | 8.7e-15 | 8.8e-15 |
| `double` | 150 | 6.5e-09 | 2.2e-15 | 2.0e-15 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

- Refinement around `posit<20,2>` converges in 267 inner iterations, as with `posit<24,2>`; `float` takes 264. `posit<16,2>` stops at 1.4e-8, just short.
- With exact accumulation, `posit<32,2>` holds a residual of 6.8e-8 past convergence; without it the residual drifts back up to 1.3e-4.
- `posit<48,2>` needs 150 iterations, as double does, and its floor is 120 times below `cfloat<48,11>`.

Iterations when only a part of the solve is in low precision, against 150 for double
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
| `posit<20,2>` | 267 |
| `bposit<20,6,5>` | 268 |
| `takum<20>` | 269 |
| `lns<20,13>` | 269 |
| `posit<24,2>` | 267 |
| `bposit<24,6,5>` | 268 |
| `takum<24>` | 267 |
| `takum_log<24>` | 266 |
| `lns<24,15>` | 268 |
| `posit<32,2>` | 266 |
| `float` | 264 |

**Hardware candidate:** 20-bit posit MINRES inside a 64-bit residual loop: the smallest full solver that worked on a saddle point. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 3,700 | 150 | 18.4 M | 1 s | 1 s | 4 s |
| 30,800 | 382 | 398.1 M | 26 s | 28 s | 80 s |
| 251,200 | 934 | 8.0 G | 9 min | 9 min | 27 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe stokes_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine stokes_3d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ stokes_3d
```

## Questions to explore

- **Manufactured solution**: discretization.
- **Viscosity contrast 1 to 1e6 (a sinking dense blob)**: the geodynamics case.
- **Preconditioners: none, diagonal, multigrid + mass matrix**: mesh independence.
- **Recurrence against true residual**: estimate drift.
- **Separate velocity and pressure norms**: hidden error.

Next: [3D Helmholtz: waves, indefiniteness and the hardest of the ten](helmholtz-3d.md)
