# 3D semiconductor: electron density over twelve decades

![How the solution takes shape](../img/applications/semiconductor_3d.png)

**Solvers:** BiCGSTAB, CGS and TFQMR with ILU(0). **Status:** working prototype; the full application is tracked in
[#61](https://github.com/stillwater-sc/mp-iterative/issues/61).

## What

Electrons cross a p-n junction, pushed by the field and by diffusion. The density $n$ falls from $10^{17}$ to about $7\times10^{4}$ per cm³ across a fraction of a micron, and the *small* values matter: they carry the leakage current. The Scharfetter-Gummel scheme gives a nonsymmetric M-matrix.

## Why a Krylov method

Device simulators solve this inside a Newton or Gummel loop, for every bias point, in 3D for modern transistors. CGS with an incomplete factorization became a standard choice in this field in the late 1980s.

## How

BiCGSTAB with ILU(0) takes 18 iterations, CGS and TFQMR 16. Without ILU(0) CGS diverges and TFQMR does not converge.

## How the solution evolves

Three surfaces of constant density, nine decades apart, start as flat sheets. In a few iterations they bend down around the n-type well, and by iteration 9 the error is 2e-4. Convergence is this fast because ILU(0) of an M-matrix is a very good preconditioner.

## Where the numerics get hard

- **Dynamic range.** The solution spans $e^{28}\approx10^{12}$. A 2-norm residual cannot see the minority carriers, so this application is judged by the largest *componentwise* relative error.
- **Units.** Posits are most precise near 1 and coarse at $10^{17}$. In raw densities, rounding the right-hand side alone costs `posit<32,2>` everything beyond 1.7e-4.
- **Exponential coefficients.** The Bernoulli function must be computed without cancellation.
- **Irregular CGS residuals**, as in the 2D problem.

## What each number type achieves

4,096 unknowns, 27,136 matrix entries, `bicgstab`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 3.6e-07 | 3.6e-07 | 2.6e-07 |
| `posit<32,2>` | not reached | 1.7e-04 | 1.7e-04 | 1.7e-04 |
| `cfloat<40,8>` | 18 | 5.8e-09 | 3.3e-09 | 3.3e-09 |
| `posit<40,2>` | stops early at 18 | 6.9e-07 | 6.9e-07 | 6.9e-07 |
| `cfloat<48,11>` | 18 | 5.0e-09 | 1.1e-10 | 1.1e-10 |
| `posit<48,2>` | 18 | 5.9e-09 | 2.8e-09 | 2.8e-09 |
| `posit<56,2>` | 18 | 5.0e-09 | 1.1e-11 | 1.1e-11 |
| `double` | 18 | 5.0e-09 | 6.5e-16 | 3.4e-16 |

## Mixed-precision opportunities

- **Scaling is the lesson.** In units of the doping, the standard practice in device codes, `posit<32,2>` improves from 1.7e-4 to 2.0e-8, and is then 16 times better than `float` (3.3e-7). Unscaled it is 500 times worse.
- Raw, `posit<40,2>` reports convergence but stops at a true residual of 6.9e-7, because the data itself was rounded. A float keeps its relative precision at any magnitude inside its range (though $10^{17}$ overflows a 16-bit one); a posit loses digits away from 1.
- Refinement around `posit<20,2>` takes 20 iterations, and ILU(0) in `posit<12,2>` also 20, against double's 18.

Iterations when only a part of the solve is in low precision, against 18 for double
throughout. "Fails" means not within five times that.

| type | preconditioner only | whole solve, refined in double |
|---|---|---|
| `posit<8,2>` | 75 | fails |
| `posit<12,2>` | 20 | fails |
| `posit<16,2>` | 17 | fails |
| `cfloat<16,5>` | 17 | fails |
| `posit<20,2>` | 17 | 20 |
| `posit<24,2>` | 18 | 20 |
| `posit<32,2>` | 18 | 21 |
| `float` | 18 | 21 |

**Hardware candidate:** A 12-bit ILU engine under a 32-bit posit solver, *with the scaling built into the data path*. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 4,096 | 18 | 5.8 M | < 1 s | < 1 s | < 1 s |
| 32,768 | 36 | 95.0 M | 6 s | 6 s | 16 s |
| 262,144 | 54 | 1.1 G | 74 s | 75 s | 3 min |

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe semiconductor_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine semiconductor_3d
```

## Questions to explore

- **Equilibrium, zero bias**: exact solution $n\propto e^\psi$.
- **Junction drop 10 to 60 thermal voltages**: dynamic range.
- **Raw, doping-scaled and Slotboom variables**: units and symmetry.
- **Exponent size: es = 1, 2, 3 and 8- or 11-bit IEEE exponents**: range against precision.
- **Full Gummel loop with Poisson**: error through the nonlinear loop.

Next: [3D quantum mechanics: finding an excited orbital](quantum-orbital-3d.md)
