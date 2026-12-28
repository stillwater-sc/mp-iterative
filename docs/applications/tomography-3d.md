# 3D tomography: seeing inside from the outside

![How the solution takes shape](../img/applications/tomography_3d.png)

**Solvers:** CG on the normal equations (CGLS), matrix-free. **Status:** working prototype; the full application is tracked in
[#63](https://github.com/stillwater-sc/mp-iterative/issues/63).

## What

A scanner records line integrals of the density from many angles. Reconstruction finds the volume whose projections match: $\min_x\|Px-d\|^2+\lambda\|x\|^2$. $P$ is rectangular, the data is noisy, and the problem is ill-posed.

## Why a Krylov method

$P^TP$ is far denser than $P$ and is never formed. All a solver may use is "project" and "back-project", which is exactly the interface of a Krylov method. Here the iterates themselves are the product: a radiologist looks at the picture of iteration 20.

## How

CG on $(P^TP+\lambda I)x=P^Td$, 170 iterations to 1e-8 at $12^3$. In practice one stops much earlier: CG picks up smooth components first and noise last, so the iteration count acts as a regularization parameter. (That is called semi-convergence.)

## How the solution evolves

Iteration 1 is a blur: the plain back-projection. The bright shell and both inclusions are there by iteration 14, and their edges sharpen after that. Later iterations change little that the eye can see, while the residual falls by orders of magnitude.

## Where the numerics get hard

- **The condition number is squared**: $\kappa(P^TP)=\kappa(P)^2$. LSQR and LSMR avoid part of the damage; MTL5 does not have them yet.
- **Long sums**: a ray crosses many voxels, and back-projection sums over all angles.
- **Noise.** One percent data noise makes 1e-8 accuracy meaningless to the user, though not to the numerical analyst.
- **Orthogonality loss** delays convergence visibly: 170 iterations in double, 198 in `posit<48,2>`, 315 in `posit<32,2>`.

## What each number type achieves

1,728 unknowns, 36,120 projector entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.4e-07 | 1.4e-07 | 9.9e-08 |
| `posit<32,2>` | 315 | 9.1e-09 | 9.1e-09 | 7.0e-09 |
| `cfloat<40,8>` | 203 | 9.4e-09 | 5.4e-10 | 4.7e-10 |
| `posit<40,2>` | 208 | 9.8e-09 | 4.2e-11 | 3.0e-11 |
| `cfloat<48,11>` | 194 | 8.5e-09 | 1.7e-11 | 1.6e-11 |
| `posit<48,2>` | 198 | 9.2e-09 | 1.4e-13 | 1.1e-13 |
| `posit<56,2>` | 180 | 9.5e-09 | 6.2e-16 | 4.2e-16 |
| `double` | 170 | 8.4e-09 | 2.3e-16 | 2.9e-16 |

## Mixed-precision opportunities

- The best case for *short* formats, because the data has only about 7 good bits: `posit<32,2>` reaches 1e-8, which `float` does not.
- A quire cuts `posit<32,2>` from 315 to 224 iterations, a saving of 29%.
- Refinement around `posit<20,2>` converges to 1e-8 in 333 inner iterations. For an image, 16 bits without refinement should be enough; that has to be judged against the phantom.

Iterations when only a part of the solve is in low precision, against 170 for double
throughout. "Fails" means not within five times that.

| type | whole solve, refined in double |
|---|---|
| `posit<8,2>` | fails |
| `posit<12,2>` | fails |
| `posit<16,2>` | fails |
| `cfloat<16,5>` | fails |
| `posit<20,2>` | 333 |
| `posit<24,2>` | 314 |
| `posit<32,2>` | 271 |
| `float` | 275 |

**Hardware candidate:** A 16-bit projector and back-projector with exact accumulation along each ray, streaming to a 32-bit posit CG. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 1,728 | 170 | 28.7 M | 2 s | 2 s | 7 s |
| 13,824 | 223 | 593.0 M | 37 s | 37 s | 3 min |
| 110,592 | 230 | 9.7 G | 10 min | 10 min | 44 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe tomography_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine tomography_3d
```

## Questions to explore

- **Noise 0, 0.1, 1 and 5 percent**: semi-convergence.
- **Few angles and limited angles**: ill-posedness.
- **Projector adjoint test**: correctness.
- **Projector in 8 to 32 bits**: where low precision can live.
- **CGLS against LSQR**: the squared condition number.

Next: [Hardware opportunities](hardware.md)
