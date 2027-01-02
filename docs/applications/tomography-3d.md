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

## Convergence

![Error and residual against iteration for five number types](../img/applications/tomography_3d_convergence.png)

- **Precision costs iterations from the start.** The lines part at iteration 100, far above any floor: to 1e-8 it takes 170 iterations in double, 198
  in `posit<48,2>`, 208 in `posit<40,2>` and 243 in `posit<32,2>`. CG loses the orthogonality of its directions and has to repeat work. (With a tolerance `posit<32,2>`
  took 315: it restarted on the way.)
- **A small residual, a much larger error.** Squaring the condition number shows: at a residual near 1e-8 the error of `posit<32,2>` is 1e-5.
- **The picture is finished early.** Two percent of error, all that noisy data are worth, takes 52 iterations in double and 60 in `float`.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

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
| `bposit<32,6,5>` | not reached | 7.4e-08 | 7.2e-08 | 4.3e-08 |
| `takum<32>` | not reached | 2.1e-08 | 1.7e-08 | 1.0e-08 |
| `takum_log<32>` | not reached | 3.5e-08 | 1.3e-08 | n/a |
| `lns<32,23>` | not reached | 1.7e-07 | 1.2e-07 | n/a |
| `cfloat<40,8>` | 203 | 9.4e-09 | 5.4e-10 | 4.7e-10 |
| `posit<40,2>` | 208 | 9.8e-09 | 4.2e-11 | 3.0e-11 |
| `bposit<40,6,5>` | 209 | 3.8e-09 | 2.7e-10 | 2.0e-10 |
| `takum<40>` | 209 | 4.0e-09 | 6.5e-11 | 4.0e-11 |
| `takum_log<40>` | 202 | 8.6e-09 | 5.5e-11 | n/a |
| `lns<40,31>` | 203 | 9.3e-09 | 4.7e-10 | n/a |
| `cfloat<48,11>` | 194 | 8.5e-09 | 1.7e-11 | 1.6e-11 |
| `posit<48,2>` | 198 | 9.2e-09 | 1.4e-13 | 1.1e-13 |
| `bposit<48,6,5>` | 190 | 9.2e-09 | 1.0e-12 | 9.1e-13 |
| `takum<48>` | 190 | 8.4e-09 | 2.5e-13 | 2.0e-13 |
| `takum_log<48>` | 191 | 8.4e-09 | 2.1e-13 | n/a |
| `lns<48,36>` | 195 | 9.3e-09 | 1.5e-11 | n/a |
| `posit<56,2>` | 180 | 9.5e-09 | 6.2e-16 | 4.2e-16 |
| `bposit<56,6,5>` | 177 | 9.6e-09 | 4.1e-15 | 3.7e-15 |
| `takum<56>` | 179 | 8.7e-09 | 1.0e-15 | 6.2e-16 |
| `double` | 170 | 8.4e-09 | 2.3e-16 | 2.9e-16 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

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
| `posit<20,2>` | 333 |
| `bposit<20,6,5>` | 550 |
| `takum<20>` | 345 |
| `lns<20,13>` | 358 |
| `posit<24,2>` | 314 |
| `bposit<24,6,5>` | 316 |
| `takum<24>` | 307 |
| `takum_log<24>` | 304 |
| `lns<24,15>` | 321 |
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
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ tomography_3d
```

## Questions to explore

- **Noise 0, 0.1, 1 and 5 percent**: semi-convergence.
- **Few angles and limited angles**: ill-posedness.
- **Projector adjoint test**: correctness.
- **Projector in 8 to 32 bits**: where low precision can live.
- **CGLS against LSQR**: the squared condition number.

Next: [Number formats](number-formats.md)
