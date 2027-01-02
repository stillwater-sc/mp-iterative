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

## Convergence

![Error and residual against iteration for five number types](../img/applications/helmholtz_3d_convergence.png)

- **Here low precision does cost iterations.** To a residual near 1e-8: about 290 in double, 400 in `posit<48,2>`, 560 in `posit<40,2>`. The lines
  part long before any floor, because IDR(s) on an indefinite matrix amplifies rounding errors.
- **Nothing happens for 150 iterations**, and the way there is rough: at iteration 50 double's residual jumps to 2,400.
- **`float` never gets a usable answer**: its error is still 7% after 720 iterations. `posit<32,2>` gets to 1e-5 and drifts off again.
- **The solver is honest.** MTL5's IDR(s) goes back to the true residual so often that the dashed lines lie under the solid ones.

Each point is a solve of its own, stopped at that iteration, about every seventh. Peaks in between do not show.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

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
| `bposit<32,6,5>` | not reached | 2.6e-05 | 2.6e-05 | 1.9e-05 |
| `takum<32>` | not reached | 2.2e-05 | 6.6e-07 | 7.8e-06 |
| `takum_log<32>` | not reached | 3.1e-05 | 5.5e-06 | n/a |
| `lns<32,23>` | not reached | 1.4e-01 | 3.1e-02 | n/a |
| `cfloat<40,8>` | 669 | 8.4e-09 | 8.4e-09 | 7.0e-09 |
| `posit<40,2>` | 544 | 8.1e-09 | 1.0e-09 | 4.7e-09 |
| `bposit<40,6,5>` | 513 | 7.1e-09 | 5.1e-09 | 9.9e-09 |
| `takum<40>` | 426 | 1.0e-08 | 6.2e-09 | 2.3e-09 |
| `takum_log<40>` | 463 | 7.4e-09 | 7.4e-09 | n/a |
| `lns<40,31>` | 604 | 9.9e-09 | 9.9e-09 | n/a |
| `cfloat<48,11>` | 486 | 3.9e-09 | 3.4e-10 | 7.8e-10 |
| `posit<48,2>` | 394 | 7.4e-09 | 1.3e-11 | 1.3e-11 |
| `bposit<48,6,5>` | 398 | 8.6e-09 | 2.7e-10 | 1.2e-11 |
| `takum<48>` | 364 | 8.5e-09 | 4.1e-11 | 7.5e-10 |
| `takum_log<48>` | 354 | 8.3e-09 | 5.2e-10 | n/a |
| `lns<48,36>` | 421 | 9.1e-09 | 2.8e-10 | n/a |
| `posit<56,2>` | 333 | 8.1e-09 | 1.3e-12 | 7.3e-15 |
| `bposit<56,6,5>` | 337 | 8.7e-09 | 6.1e-13 | 3.6e-14 |
| `takum<56>` | 346 | 6.6e-09 | 4.3e-12 | 2.8e-12 |
| `double` | 288 | 9.2e-09 | 8.0e-15 | 4.6e-13 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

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
| `posit<24,2>` | fails |
| `bposit<24,6,5>` | fails |
| `takum<24>` | fails |
| `takum_log<24>` | fails |
| `lns<24,15>` | fails |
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
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ helmholtz_3d
```

## Questions to explore

- **Damping 0 to 0.5**: distance from singularity.
- **Frequency sweep at fixed cells per wavelength**: growth of the indefinite part.
- **BiCGSTAB(1, 2, 4, 8) and IDR(1, 4, 8)**: polynomial degree.
- **Width sweep from 32 to 64 bits**: precision buys iterations.
- **Shifted-Laplacian preconditioner in 12 to 32 bits**: where low precision can live.

Next: [3D semiconductor: electron density over twelve decades](semiconductor-3d.md)
