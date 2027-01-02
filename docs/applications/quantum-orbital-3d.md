# 3D quantum mechanics: finding an excited orbital

![How the solution takes shape](../img/applications/quantum_orbital_3d.png)

**Solver:** MINRES. **Status:** working prototype of one solve at a fixed shift. The outer inverse iteration and the BiCGSTAB(ell)
cross-check are planned for the full application, tracked in
[#62](https://github.com/stillwater-sc/mp-iterative/issues/62).

## What

The stationary states of an electron satisfy $H\psi=E\psi$. The lowest state is easy to find; an excited one in the middle of the spectrum is not. Shift-and-invert solves $(H-\sigma I)x=b$ with $\sigma$ next to the wanted energy, which amplifies exactly that orbital. We look for hydrogen's 2p.

## Why a Krylov method

$H$ is a 3D grid operator, so factoring $H-\sigma I$ is out of reach at useful sizes. The matrix is symmetric, indefinite, and nearly singular *on purpose*.

## How

One MINRES solve takes 67 iterations at $18^3$ with $\sigma=-0.13$ Hartree. That one solve is what the prototype does. In the full application a few outer iterations, with the shift updated to the Rayleigh quotient, will converge to the orbital.

## How the solution evolves

For ten iterations there is nothing. Then the two lobes of the 2p orbital appear together, at iteration 14, and agree with the solution of this linear system to 4 digits by iteration 35 while the residual is still 2e-3. The error runs ahead of the residual because the solution is dominated by one eigenvector.

## Convergence

![Error and residual against iteration for five number types](../img/applications/quantum_orbital_3d_convergence.png)

- **The error runs ahead.** For ten iterations nothing happens; then the error overtakes the residual, and from iteration 35 on it is 30 to 85 times
  smaller in double. A nearly singular matrix, which should be bad news, puts most of the solution into the one direction we want.
- **So low precision looks better than its residual.** `posit<32,2>` levels off at a residual of 2e-5 with an error of 2e-7.
- **The error comes down in two steps**, the second long after the residual has stopped: MINRES goes on improving the solution along that direction.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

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
| `bposit<32,6,5>` | not reached | 1.4e-04 | 1.4e-04 | 1.4e-04 |
| `takum<32>` | not reached | 6.2e-05 | 6.2e-05 | 5.5e-05 |
| `takum_log<32>` | not reached | 4.0e-05 | 4.0e-05 | n/a |
| `lns<32,23>` | not reached | 2.0e-04 | 2.0e-04 | n/a |
| `cfloat<40,8>` | not reached | 1.1e-06 | 1.1e-06 | 1.0e-06 |
| `posit<40,2>` | not reached | 9.4e-08 | 9.4e-08 | 8.2e-08 |
| `bposit<40,6,5>` | not reached | 5.7e-07 | 5.7e-07 | 4.8e-07 |
| `takum<40>` | not reached | 2.4e-07 | 2.4e-07 | 2.5e-07 |
| `takum_log<40>` | not reached | 1.9e-07 | 1.9e-07 | n/a |
| `lns<40,31>` | not reached | 7.6e-07 | 7.6e-07 | n/a |
| `cfloat<48,11>` | not reached | 3.6e-08 | 3.6e-08 | 3.2e-08 |
| `posit<48,2>` | 67 | 6.5e-09 | 3.5e-10 | 3.6e-10 |
| `bposit<48,6,5>` | 67 | 7.0e-09 | 2.5e-09 | 2.1e-09 |
| `takum<48>` | 67 | 6.6e-09 | 1.0e-09 | 7.4e-10 |
| `takum_log<48>` | 67 | 6.6e-09 | 7.1e-10 | n/a |
| `lns<48,36>` | not reached | 2.4e-08 | 2.4e-08 | n/a |
| `posit<56,2>` | 67 | 6.5e-09 | 1.7e-12 | 1.5e-12 |
| `bposit<56,6,5>` | 67 | 6.5e-09 | 9.0e-12 | 8.7e-12 |
| `takum<56>` | 67 | 6.5e-09 | 4.1e-12 | 3.7e-12 |
| `double` | 67 | 6.5e-09 | 5.6e-13 | 5.6e-13 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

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
| `posit<24,2>` | 173 |
| `bposit<24,6,5>` | fails |
| `takum<24>` | fails |
| `takum_log<24>` | fails |
| `lns<24,15>` | fails |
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
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ quantum_orbital_3d
```

## Questions to explore

- **Harmonic oscillator**: energies known exactly.
- **Shift distance 1e-1 to 1e-6**: near-singular solves.
- **Inner tolerance 1e-1 to 1e-10**: inexact inverse iteration.
- **Degenerate 2p triple**: subspaces.
- **Double-well molecule**: close eigenvalues.

Next: [3D tomography: seeing inside from the outside](tomography-3d.md)
