# 3D Helmholtz: waves, indefiniteness and the hardest of the ten

![How the solution takes shape](../img/applications/helmholtz_3d.png)

**Solvers:** IDR(s), BiCGSTAB(ell), GMRES(m), QMR, BiCG. **Status:** working prototype; the full application is tracked in
[#60](https://github.com/stillwater-sc/mp-iterative/issues/60).

## What

A point source hums at one frequency in a two-layer medium: $-\nabla^2u-k^2(1+0.1i)u=f$. Seismic imaging, room acoustics and antenna design all solve this. The small imaginary part is absorption.

## Why a Krylov method

Waves need about ten cells per wavelength, so 3D problems get large fast, and a direct factorization of a useful seismic volume takes terabytes. Yet Krylov methods struggle too: the matrix is indefinite and far from normal, and classical preconditioners do not help. That tension makes this the robustness test.

## How

The prototype splits $u$ into real and imaginary parts, which gives a real nonsymmetric system of twice the size. IDR(4) takes 288 iterations and BiCGSTAB(4) 58 cycles of eight products. GMRES(30) stagnates at 4e-2 after 3000. Doubling the grid at fixed cells per wavelength takes IDR(4) from 288 to 16,042 iterations, so the full application needs the shifted-Laplacian preconditioner.

## How the solution evolves

Wave fronts leave the source, hit the walls and come back. Iterations 18 and 55 show large wrong waves, an error of 200%, before the reflections cancel. Nothing useful is visible until the last third of the iterations.

## Where the numerics get hard

- **Many eigenvalues on both sides of zero**, more of them as the frequency rises.
- **Eigenvalues near the imaginary axis** defeat BiCGSTAB's degree-one smoothing step; BiCGSTAB(ell) and IDR(s) use better polynomials.
- **Large intermediate values**: the residual peaks before it falls, and the peak times the unit roundoff bounds the final accuracy.
- **The iteration count itself depends on the precision**: 288 in double, 394 in `posit<48,2>`, 486 in `cfloat<48,11>`, 669 in `cfloat<40,8>`.
- **Real splitting mirrors the spectrum** and can double the iterations against complex arithmetic.

## What each number type achieves

5,488 unknowns, 41,552 matrix entries, `idr_s`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 3.9e-03 | 3.9e-03 | 1.0e-03 |
| `posit<32,2>` | not reached | 6.3e-07 | 6.3e-07 | 1.7e-06 |
| `cfloat<40,8>` | 669 | 8.4e-09 | 8.4e-09 | 7.0e-09 |
| `posit<40,2>` | 544 | 8.1e-09 | 1.0e-09 | 4.7e-09 |
| `cfloat<48,11>` | 486 | 3.9e-09 | 3.4e-10 | 7.8e-10 |
| `posit<48,2>` | 394 | 7.4e-09 | 1.3e-11 | 1.3e-11 |
| `posit<56,2>` | 333 | 8.1e-09 | 1.3e-12 | 7.3e-15 |
| `double` | 288 | 9.2e-09 | 8.0e-15 | 4.6e-13 |

## Mixed-precision opportunities

- This one resists. `posit<48,2>` takes 37% more iterations than double, which eats the 25% it saves in traffic.
- Low-precision refinement failed for every type tried within five times double's iterations; `posit<32,2>` got to 2.2e-7.
- A quire helped in some types and hurt in others. No ordering can be claimed.
- What remains is a low-precision *preconditioner*: the shifted Laplacian is solved only roughly, by one multigrid cycle.

Iterations when only a part of the solve is in low precision, against 288 for double
throughout. "Fails" means not within five times that.

| type | whole solve, refined in double |
|---|---|
| `posit<8,2>` | fails |
| `posit<12,2>` | fails |
| `posit<16,2>` | fails |
| `cfloat<16,5>` | fails |
| `posit<20,2>` | fails |
| `posit<24,2>` | fails |
| `posit<32,2>` | fails |
| `float` | fails |

**Hardware candidate:** Keep the outer solver at 56 or 64 bits (`posit<56,2>`: 333 iterations). Spend the custom hardware on a 16-bit multigrid cycle for the shifted Laplacian. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 5,488 | 288 | 76.1 M | 5 s | 5 s | 13 s |
| 43,904 | 16,042 | 34.2 G | 36 min | 36 min | 1.6 h |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe helmholtz_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine helmholtz_3d
```

## Questions to explore

- **Damping 0 to 0.5**: distance from singularity.
- **Frequency sweep at fixed cells per wavelength**: growth of the indefinite part.
- **BiCGSTAB(1, 2, 4, 8) and IDR(1, 4, 8)**: polynomial degree.
- **Width sweep from 32 to 64 bits**: precision buys iterations.
- **Shifted-Laplacian preconditioner in 12 to 32 bits**: where low precision can live.

Next: [3D semiconductor: electron density over twelve decades](semiconductor-3d.md)
