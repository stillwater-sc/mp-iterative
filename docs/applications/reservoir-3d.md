# 3D reservoir: pressure in layered, channelled rock

![How the solution takes shape](../img/applications/reservoir_3d.png)

**Solvers:** CG with IC(0); BiCGSTAB as a cross-check. **Status:** a full application, `reservoir_3d`, with studies and tests, tracked in
[#56](https://github.com/stillwater-sc/mp-iterative/issues/56).

## What

Water is injected into one well and pushes oil toward four producers. The pressure obeys Darcy's law, $-\nabla\cdot(K\nabla p)=q$, with a permeability $K$ that varies by some ten orders of magnitude: sand channels, tight layers, and a shale barrier with one hole in it.

## Why a Krylov method

This is where direct solvers give out. On a 3D grid with $n$ cells a sparse Cholesky factor takes $O(n^{4/3})$ memory and $O(n^2)$ work. An industrial model has $10^6$ to $10^8$ cells and needs a new pressure every time step. CG needs five vectors and the matrix.

## How

**The model.** The box is cut into cells, each with its own permeability $k$. What flows from a cell to its neighbour is the pressure difference times a
transmissibility, $T=\frac{A}{L}\,\frac{2k_1k_2}{k_1+k_2}$: face area over distance, times the harmonic mean, so that one tight cell is enough to block the
way. Nothing leaves through the sides. The wells run from top to bottom, the injector in the middle at pressure 1 and the producers in the corners at 0. The program
turns that into m³/day for a pressure drop, a viscosity and a cell size of your choice.

**The rock** is random layers with winding channels of sand. Vertical permeability is a tenth of the horizontal. Halfway down lies a
layer of shale, $e^{19}$ or 1.8e8 times tighter than the sand, with a hole in one corner.

**The solver** is CG with an incomplete Cholesky preconditioner, IC(0): the Cholesky factor kept only where $A$ already has entries. It takes 134
iterations at $16^3$, where the diagonal alone takes 434. Without a preconditioner CG needs 26,174, and after the first 3,000 its small residual hides a 23% error. BiCGSTAB with the
same IC(0) finds the same rates in 136 iterations, each with two products in place of one.

## How the solution evolves

The isobars first grow around the injector above the shale. The pressure far from it follows later: at iteration 35 the error is 41%, most of it in the
upper layers, and at iteration 69 it is 4.5%, half of it in the bottom two layers.

## Convergence

![Error and residual against iteration for five number types](../img/applications/reservoir_3d_convergence.png)

- **The residual is quick to flatter.** After 3 iterations it is below 1e-2, and the error is still 92%. At iteration 35 the residual is
  1.5e-3 and the error 41%. Look at the left graph, not the right.
- **The gap stays.** At its floor `float` has a residual of 2e-6 and an error of 1e-4; `posit<32,2>` does only twice as well in the error,
  though its residual is 13 times lower.
- **From 32 bits up, precision costs no iterations here**, IC(0) included: these five types fall together until each reaches its floor.
  In 16 bits IC(0) does cost iterations, as shown under the mixed-precision opportunities below.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **The residual lies.** Unpreconditioned CG reports a relative residual of 1.9e-6 with a forward error of 0.23. All of that error is in the one
  layer of shale: its equations have coefficients of 1e-5 in a system whose largest are in the thousands, so they hardly show in $\|b-Ax\|$.
- **Coefficients over ten decades**, so the format needs dynamic range as well as precision.
- **A nearly isolated region has a tiny eigenvalue of its own**, and CG can stop before it has seen it. The next section shows how badly that can end.
- **The incomplete factorization can break down** when rounding makes a pivot zero or negative: in `posit<8,2>` it does.

## The shale that hides an error

Close the hole, and let the wells end above the shale. Now the lower half of the reservoir is connected to the wells only through the shale itself. Its
pressure is well defined: something in between that of the wells. CG with IC(0) solves the system to 1e-8 in 94 iterations and reports success.
**The pressure below the shale is then 95% wrong.**

![Residual, error above the shale and error below it, against iteration](../img/applications/reservoir_3d_hidden.png)

<video controls muted playsinline preload="none" width="1280" height="720" style="width: 100%; height: auto" poster="../img/applications/reservoir_3d_iterates.png" src="../img/applications/reservoir_3d_iterates.mp4" aria-label="CG with IC(0) on the reservoir with its shale closed, in double and in 32-bit posits, side by side: pressure and error in a block cut open at the injector, and residual and error against iteration"></video>

[Every iterate in `double` and in `posit<32,2>`](../img/applications/reservoir_3d_iterates.mp4) (20 seconds, no sound). The block is cut open at the injector. The
first 160 iterations have a frame each, the rest every second one, and the solves run on past the tolerance.

- **At iteration 94 `double` reports success**, and the block below the shale is still empty. So it stays for another 35 iterations.
- **Then it fills within 20 iterations**, all of it at once: the pressure there is nearly constant, and one eigenvector holds it. By iteration 150 the error
  below the shale is 0.2%.
- **In `posit<32,2>` it never fills.** The residual stops at 2e-7, and rounding drowns the little that the lower half adds to it. After 400 iterations the
  pressure there is still 88% wrong. `float` does worse: it finds the region, overshoots, and ends at five times the true pressure with the wrong sign.

It is the same with the diagonal as preconditioner. Nothing in the solver's own numbers warns of it. Only after 130 iterations does CG find the eigenvalue, and the residual climbs by three
decades on the way. All the cases, in double to 1e-8, with the errors above and below the top of the shale:

| shale | wells | preconditioner | iterations | error above | error below |
|---|---|---|---|---|---|
| none | full depth | IC(0) | 139 | 8.8e-8 | 7.4e-8 |
| with the hole | full depth | IC(0) | 134 | 1.7e-7 | 2.0e-7 |
| closed | full depth | IC(0) | 135 | 1.0e-7 | 1.1e-7 |
| none | above the shale | IC(0) | 158 | 1.0e-7 | 1.6e-7 |
| with the hole | above the shale | IC(0) | 155 | 1.1e-7 | 1.9e-7 |
| closed | above the shale | IC(0) | **94** | 2.1e-5 | **0.95** |
| closed | above the shale | diagonal | **308** | 2.1e-5 | **0.95** |
| closed | full depth | none | 24,104 | 2.6e-6 | 5.2e-3 |

- **The shale alone is harmless.** Wells through it hold the lower half in place, and one small hole is connection enough.
- **A smaller tolerance finds it**, if the arithmetic can reach it. To 1e-11, on the closed case with the short wells:

| type | iterations to 1e-11 | error in the pressures |
|---|---|---|
| `double` | 177 | 6.0e-10 |
| `posit<48,2>` | 232 | 8.9e-5 |
| `takum<48>` | 233 | 9.7e-5 |
| `cfloat<48,11>` | not in 1,000 | 1.9e-3 |
| `posit<40,2>` | not in 1,000 | 1.1e-2 |
| `cfloat<40,8>` | not in 1,000 | 0.13 |

**This is where low precision loses.** At 1e-8 all of these types are as wrong as double, and no more. Beyond it, 48 bits give four digits where double gives nine, and 40 bits
give two at best. The injection rate, on the other hand, is right to 1e-6 in double at 1e-8 already: the wells do not feel the lower half. Whether the error matters depends on what you ask.

At a contrast of 1e12 the lower half is cut off so well that even the program's reference solution, refined in extended precision, cannot be trusted: it says so and stops.

The proper cure is to tell CG about the region: deflation, which takes the nearly constant vector of each isolated region out of the problem. MTL5 does not have it yet.

## What each number type achieves

4,096 unknowns, 27,136 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-06 | 1.7e-06 | 3.6e-07 |
| `posit<32,2>` | not reached | 1.7e-07 | 1.7e-07 | 9.9e-08 |
| `bposit<32,6,5>` | not reached | 7.0e-07 | 7.0e-07 | 2.1e-07 |
| `takum<32>` | not reached | 3.5e-07 | 3.5e-07 | 2.1e-07 |
| `takum_log<32>` | not reached | 2.2e-07 | 2.2e-07 | n/a |
| `lns<32,23>` | not reached | 1.2e-06 | 1.2e-06 | n/a |
| `cfloat<40,8>` | 138 | 5.7e-09 | 5.7e-09 | 6.9e-09 |
| `posit<40,2>` | 136 | 6.5e-09 | 6.7e-10 | 6.4e-10 |
| `bposit<40,6,5>` | 137 | 7.5e-09 | 4.6e-09 | 4.6e-09 |
| `takum<40>` | 136 | 8.4e-09 | 1.2e-09 | 1.3e-09 |
| `takum_log<40>` | 136 | 9.6e-09 | 1.1e-09 | n/a |
| `lns<40,31>` | 138 | 6.0e-09 | 6.0e-09 | n/a |
| `cfloat<48,11>` | 136 | 8.7e-09 | 3.0e-10 | 2.8e-10 |
| `posit<48,2>` | 135 | 9.9e-09 | 3.1e-12 | 3.3e-12 |
| `bposit<48,6,5>` | 135 | 8.8e-09 | 2.2e-11 | 2.2e-11 |
| `takum<48>` | 136 | 5.9e-09 | 5.3e-12 | 5.8e-12 |
| `takum_log<48>` | 136 | 5.3e-09 | 4.6e-12 | n/a |
| `lns<48,36>` | 136 | 9.4e-09 | 3.9e-10 | n/a |
| `posit<56,2>` | 134 | 8.0e-09 | 1.0e-14 | 1.1e-14 |
| `bposit<56,6,5>` | 134 | 9.1e-09 | 7.0e-14 | 1.6e-14 |
| `takum<56>` | 135 | 5.9e-09 | 2.1e-14 | 1.3e-14 |
| `double` | 134 | 8.1e-09 | 2.0e-15 | 6.5e-16 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

**The well rates are far better than the pressures.** At double's tolerance the injection rate has an error of 3e-11, where the pressures have 1.9e-7. `float`, which never
reaches 1e-8, still gets the rate right to 1.4e-5 and `posit<32,2>` to 8.5e-6. If the rates are all you want, 32 bits are enough on this problem.

**Scaling does not help.** Posits have most digits near 1, so the matrix was scaled symmetrically to a diagonal between 1/2 and 2, by powers of two, which is exact (`--study scaling`):

| type | iterations | lowest residual | iterations, scaled | lowest residual, scaled |
|---|---|---|---|---|
| `float` | not reached | 1.7e-6 | not reached | 1.8e-6 |
| `posit<32,2>` | not reached | 1.7e-7 | not reached | 1.7e-7 |
| `cfloat<40,8>` | 138 | 5.7e-9 | 139 | 4.2e-9 |
| `posit<40,2>` | 136 | 6.7e-10 | 138 | 1.2e-9 |
| `cfloat<48,11>` | 136 | 3.0e-10 | 137 | 3.0e-10 |
| `posit<48,2>` | 135 | 3.1e-12 | 137 | 4.0e-12 |
| `takum<48>` | 136 | 5.3e-12 | 137 | 9.3e-12 |

The one clear gain is in the pressures of `posit<32,2>`, whose error falls from 6.0e-5 to 1.5e-5.

**Nor do exact sums.** A quire in $Ax$ lowers the floor of `posit<32,2>` from 1.7e-7 to 1.0e-7, and no combination of accumulators changes the
iterations of a 40- or 48-bit type by more than one (`--study accumulators`).

## Is it right?

Homogeneous rock in the unit cube with $p=\cos(\pi x)\cos(\pi y)\cos(\pi z)$ has a known solution. The error falls close to fourfold
for each halving of the cells, as a second-order method should:

| grid | iterations, CG | with IC(0) | largest error | order |
|---|---|---|---|---|
| 8³ | 34 | 30 | 6.9e-3 | |
| 16³ | 77 | 58 | 1.9e-3 | 1.86 |
| 32³ | 156 | 114 | 5.1e-4 | 1.90 |
| 64³ | 307 | 226 | 1.3e-4 | 1.93 |

The iterations double with each halving: that is the $1/h$ of the theory. In the standard case what is injected comes out again: 637 m³/day for a drop of 100 bar, cells of
10 m and a viscosity of 1 cP, 39% of it at the producer of one corner.

## How much does the contrast cost?

The same rock with its largest over smallest permeability set to a given ratio. Iterations to 1e-8 at $16^3$:

| contrast | no preconditioner | diagonal | IC(0) | `cfloat<40,8>` | `posit<40,2>` | `cfloat<48,11>` | `posit<48,2>` | `takum<48>` |
|---|---|---|---|---|---|---|---|---|
| 1 | 68 | 105 | 42 | 43 | 42 | 42 | 42 | 42 |
| 1e2 | 361 | 161 | 53 | 54 | 53 | 53 | 53 | 53 |
| 1e4 | 2,000 | 202 | 70 | 72 | 71 | 71 | 70 | 70 |
| 1e6 | 8,038 | 281 | 94 | 98 | 97 | 95 | 95 | 96 |
| 1e8 | 21,857 | 416 | 128 | 131 | 129 | 129 | 128 | 128 |
| 1e10 | 15,647 | 592 | 164 | 174 | 172 | 166 | 164 | 164 |
| 1e12 | 49,647 | 744 | 194 | 246 | 225 | 222 | 209 | 210 |

The first three columns are in double, the others with IC(0) in the type itself.

- **IC(0) tames the contrast.** Twelve decades cost it a factor of five, and CG without it a factor of 700.
- **Contrast turns into lost digits.** From 1e2 to 1e12 the pressures of double at the same residual go from 8e-9 to 1e-6, those of `cfloat<40,8>` from 1e-8 to 9e-6. `float` and `posit<32,2>` do not
  reach 1e-8 at any contrast, not even in homogeneous rock.
- **The range of the types is not the limit here**: 40 bits cope with twelve decades, at 16 to 27% more iterations.

## Real rock: SPE10

Model 2 of the tenth SPE comparative project is a public benchmark of 60 × 220 × 85 cells, a shallow-marine sand on top of river channels. `scripts/fetch_spe10.sh` gets it. Wells
here follow Peaceman's formula with a radius of 0.1 m. In double, with IC(0), to 1e-8:

| layers | rock | unknowns | iterations | injected at 100 bar | shares of the producers |
|---|---|---|---|---|---|
| 1 to 5 | sand | 66,000 | 323 | 55 m³/day | 20, 63, 4, 13% |
| 36 to 40 | channels | 66,000 | 856 | 50 m³/day | 0.2, 35, 0.05, 64% |
| 36 to 85 | channels | 660,000 | 1,526 | 1,083 m³/day | 15, 23, 23, 39% |

The channels decide everything: in layers 36 to 40 two of the producers get next to nothing. The number types on those five layers:

| type | iterations to 1e-8 | lowest residual | error in the pressures | error in the rate |
|---|---|---|---|---|
| `float` | not reached | 9.2e-5 | 7.9e-4 | 4.7e-4 |
| `posit<32,2>` | not reached | 8.3e-6 | 6.0e-4 | 5.1e-5 |
| `cfloat<40,8>` | not reached | 1.2e-7 | 5.5e-6 | 5.3e-7 |
| `posit<40,2>` | not reached | 1.7e-8 | 1.4e-6 | 3.9e-7 |
| `cfloat<48,11>` | 866 | 7.9e-9 | 4.6e-7 | 1.9e-7 |
| `posit<48,2>` | 861 | 1.4e-10 | 4.3e-7 | 1.1e-9 |
| `takum<48>` | 862 | 1.7e-10 | 4.0e-7 | 1.2e-9 |
| `double` | 856 | 6.4e-14 | 4.3e-7 | 4.9e-11 |

**On real rock 40 bits no longer suffice.** `posit<40,2>` just misses, and `cfloat<48,11>` passes with nothing to spare, while the 48-bit posit and takum still have
almost two decades. The errors are at the tolerance, or where the type gives up. Scaling changes the floor of `posit<32,2>` only to 6.6e-6, and its error to 1.0e-4.

On these layers the diagonal takes 3,161 iterations in double, and CG without a preconditioner has not converged after 100,000.

## How few bits does the preconditioner need?

IC(0) can be computed, stored and applied in three different types. CG in double, $16^3$, on the matrix scaled to a diagonal near 1:

![Iterations with IC(0) stored, computed, applied, or all three, in 8 to 24 bits](../img/applications/reservoir_3d_ic0.png)

- **Storing takes 8 bits**, as on the [heat sink](heat-sink-2d.md): 136 iterations in `posit<8,2>` and `cfloat<8,4>`, 135 in `posit<8,1>`, against 134. In `posit<5,1>` it is 160.
- **Computing takes 12.** In 8 bits and below a pivot is rounded to zero or less. The program says so and stops. Once it gets through, the factor is as good as double's.
- **Applying is what costs.** In 16 bits it adds 18 iterations or more, in 24 bits 4 to 10. In 8 bits CG does not converge.
- **Without the scaling** storage in `posit<8,2>` still takes 137, but `cfloat<8,4>` takes 163 and `posit<6,1>` fails where it takes 140 with it.

SPE10 is less forgiving, on layers 36 to 40, where double takes 856:

| factor | iterations |
|---|---|
| stored in `posit<8,2>`, applied in double | 877 |
| stored in `posit<8,1>`, applied in `float` | 870 |
| stored in `posit<8,1>`, applied in `posit<24,2>` | 874 |
| stored and applied in `posit<16,2>` | 1,045 |
| computed in `posit<16,2>`, stored in `posit<8,1>`, applied in `float` | 871 |
| computed in `posit<12,2>` | breaks down |
| computed in `posit<16,2>` | 855 |
| computed in `cfloat<16,5>` | 856; breaks down without the scaling |

So the rule from both: **compute in 16 bits or more, store in 8, apply in 24.** That is the factor at an eighth of double's size for 2% more iterations.

## Mixed-precision opportunities

- IC(0) in 16-bit IEEE costs 164 iterations against 134; `posit<16,2>` costs 189, `posit<20,2>` 149 and `posit<12,2>` 217. The logarithmic takum is the best 16-bit format here, with 158.
- `posit<48,2>` matches double at the tolerance, 135 iterations against 134, and so does `cfloat<48,11>`.
- The counts in the table are for IC(0) computed, stored and applied in the same type, without scaling.

Iterations when only a part of the solve is in low precision, against 134 for double
throughout. "Fails" means not within five times that.

| type | preconditioner only | whole solve, refined in double |
|---|---|---|
| `posit<8,2>` | fails | fails |
| `posit<12,2>` | 217 | fails |
| `bposit<12,6,2>` | 223 | fails |
| `takum<12>` | fails | fails |
| `takum_log<12>` | fails | fails |
| `lns<12,6>` | 285 | fails |
| `cfloat<16,5>` | 164 | fails |
| `posit<16,2>` | 189 | fails |
| `bposit<16,6,5>` | 197 | fails |
| `takum<16>` | 193 | fails |
| `takum_log<16>` | 158 | fails |
| `lns<16,10>` | 298 | fails |
| `posit<20,2>` | 149 | fails |
| `bposit<20,6,5>` | 156 | fails |
| `takum<20>` | 151 | fails |
| `lns<20,13>` | 149 | fails |
| `posit<24,2>` | 138 | 270 |
| `bposit<24,6,5>` | 142 | fails |
| `takum<24>` | 143 | fails |
| `takum_log<24>` | 142 | 275 |
| `lns<24,15>` | 145 | fails |
| `posit<32,2>` | 137 | 225 |
| `float` | 138 | 227 |

**Hardware candidate:** An IC(0) engine that reads the factor in 8 bits and computes in 24, under a 48-bit outer CG. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 4,096 | 134 | 22.2 M | 1 s | 2 s | 4 s |
| 32,768 | 542 | 732.6 M | 48 s | 49 s | 2 min |
| 262,144 | 680 | 7.4 G | 8 min | 8 min | 20 min |

The application measures the speed of a type first and then sets the estimate next to the measured time (`--study cost`). Here each run had a pinned core and nothing is added for bias:

| unknowns | type | iterations | estimated | measured | measured / estimated |
|---|---|---|---|---|---|
| 4,096 | `posit<48,2>` | 135 | 1.2 s | 1.5 s | 1.21 |
| 4,096 | `cfloat<48,11>` | 136 | 1.2 s | 1.3 s | 1.05 |
| 4,096 | `takum<48>` | 136 | 0.33 s | 0.54 s | 1.60 |
| 32,768 | `posit<48,2>` | 548 | 42 s | 51 s | 1.21 |
| 32,768 | `cfloat<48,11>` | 549 | 42 s | 44 s | 1.05 |
| 32,768 | `takum<48>` | 543 | 11 s | 17 s | 1.55 |
| 262,144 | `posit<48,2>` | 680 | 6.9 min | 8.6 min | 1.25 |
| 262,144 | `posit<48,2>` + quire | 680 | 11.6 min | 9.0 min | 0.77 |
| 262,144 | `cfloat<48,11>` | 682 | 7.1 min | 7.4 min | 1.05 |
| 262,144 | `takum<48>` | 680 | 1.8 min | 2.7 min | 1.53 |

The last column compares equal iteration counts. All three types still solve a quarter of a million unknowns in double's iterations. The quire costs far less here than the 20 minutes predicted above, and its
estimate moved by half between two runs: take it as rough.

## Try it

The application is built by default. Without options it solves the standard case in double and reports the rates:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j --target reservoir_3d
export MTL5_NUM_THREADS=1
app=./build/applications/krylov/reservoir_3d/reservoir_3d
$app
$app --shale closed --wells upper                       # converged, and wrong
$app --shale closed --wells upper --rtol 1e-11          # right
$app --contrast 1e6 --seed 3 --drop 50 --viscosity 2    # other rock, other oil
$app --type "posit<48,2>" --trace history.csv           # every iterate's residual and errors
$app --ic0-store "posit<8,1>" --ic0-work "posit<24,2>"
$app --study shale                                      # also: order, contrast, types, scaling, accumulators, precond, cost
$app --study cost --grid 32 --type "posit<48,2>"        # estimated and measured time
scripts/fetch_spe10.sh && $app --spe10 data/spe10/spe_perm.dat --layers 36:40
$app --help
scripts/plot_reservoir.py build/ docs/img/applications/ # the graphs of the shale and of IC(0)
scripts/animate_iterates.py build/ docs/img/applications/ reservoir_3d   # the animation; needs ffmpeg
```

The probes compare more types:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe reservoir_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine reservoir_3d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ reservoir_3d
```

## Questions to explore

- **Another seed.** How much do the iterations vary from rock to rock?
- **Where should the wells end** for the error below the shale to matter to the rates?
- **Deflation**: with one vector for the lower half, does CG need 1e-11 at all?
- **More of SPE10**: 48 bits on all fifty channel layers.

Next: [3D elasticity: a loaded, porous cantilever](elasticity-3d.md)
