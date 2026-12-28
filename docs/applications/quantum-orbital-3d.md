# 3D quantum mechanics: finding an excited orbital

![How the solution takes shape](../img/applications/quantum_orbital_3d.png)

**Solvers:** MINRES (inner) in an inverse iteration (outer); BiCGSTAB(ell) as a cross-check. **Status:** working prototype; the full application is tracked in
[#62](https://github.com/stillwater-sc/mp-iterative/issues/62).

## What

The stationary states of an electron satisfy $H\psi=E\psi$. The lowest state is easy to find; an excited one in the middle of the spectrum is not. Shift-and-invert solves $(H-\sigma I)x=b$ with $\sigma$ next to the wanted energy, which amplifies exactly that orbital. We look for hydrogen's 2p.

## Why a Krylov method

$H$ is a 3D grid operator, so factoring $H-\sigma I$ is out of reach at useful sizes. The matrix is symmetric, indefinite, and nearly singular *on purpose*.

## How

One MINRES solve takes 67 iterations at $18^3$ with $\sigma=-0.13$ Hartree. A few outer iterations, with the shift updated to the Rayleigh quotient, converge to the orbital.

## How the solution evolves

For ten iterations there is nothing. Then the two lobes of the 2p orbital appear together, at iteration 14, and are right to 4 digits by iteration 35 while the residual is still 2e-3. The error runs ahead of the residual because the solution is dominated by one eigenvector.

## Where the numerics get hard

- **Near-singularity by design.** The closer the shift, the faster the outer iteration and the harder the inner solve.
- **The error is useful.** It points mostly along the wanted eigenvector, so a mediocre solve can still give a good orbital. The question is how low a precision the outer iteration forgives.
- **Lanczos orthogonality is lost** as soon as an eigenvalue converges, which is what we ask for.
- **The Coulomb singularity** $-1/r$ adds a few large diagonal entries.

## What each number type achieves

5,832 unknowns, 38,880 matrix entries, `minres`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 3.0e-04 | 3.0e-04 | 2.8e-04 |
| `posit<32,2>` | not reached | 2.3e-05 | 2.3e-05 | 2.1e-05 |
| `cfloat<40,8>` | not reached | 1.1e-06 | 1.1e-06 | 1.0e-06 |
| `posit<40,2>` | not reached | 9.4e-08 | 9.4e-08 | 8.2e-08 |
| `cfloat<48,11>` | not reached | 3.6e-08 | 3.6e-08 | 3.2e-08 |
| `posit<48,2>` | 67 | 6.5e-09 | 3.5e-10 | 3.6e-10 |
| `posit<56,2>` | 67 | 6.5e-09 | 1.7e-12 | 1.5e-12 |
| `double` | 67 | 6.5e-09 | 5.6e-13 | 5.6e-13 |

## Mixed-precision opportunities

- `posit<48,2>` takes 67 iterations, the same as double. `cfloat<48,11>` stalls at 3.6e-8 and never meets 1e-8.
- `posit<24,2>` inside double refinement converges in 173 iterations. 20 bits do not.
- The outer iteration corrects itself, so the inner solve may need far less than 1e-8. A 24- to 32-bit inner solver under a 64-bit Rayleigh quotient is the design to test.
- A quire made no consistent difference on this 7-point stencil.

Iterations when only a part of the solve is in low precision, against 67 for double
throughout. "Fails" means not within five times that.

| type | whole solve, refined in double |
|---|---|
| `posit<8,2>` | fails |
| `posit<12,2>` | fails |
| `posit<16,2>` | fails |
| `cfloat<16,5>` | fails |
| `posit<20,2>` | fails |
| `posit<24,2>` | 173 |
| `posit<32,2>` | 138 |
| `float` | 145 |

**Hardware candidate:** 24- to 32-bit posit MINRES as the inner engine; 64-bit only in the Rayleigh quotient. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 5,832 | 67 | 11.8 M | < 1 s | < 1 s | 2 s |
| 46,656 | 136 | 194.6 M | 13 s | 14 s | 39 s |
| 373,248 | 272 | 3.1 G | 3 min | 4 min | 10 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe quantum_orbital_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine quantum_orbital_3d
```

## Questions to explore

- **Harmonic oscillator**: energies known exactly.
- **Shift distance 1e-1 to 1e-6**: near-singular solves.
- **Inner tolerance 1e-1 to 1e-10**: inexact inverse iteration.
- **Degenerate 2p triple**: subspaces.
- **Double-well molecule**: close eigenvalues.

Next: [3D tomography: seeing inside from the outside](tomography-3d.md)
