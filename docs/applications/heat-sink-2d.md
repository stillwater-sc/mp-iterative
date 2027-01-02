# 2D heat sink: conjugate gradients from scratch

![How the solution takes shape](../img/applications/heat_sink_2d.png)

**Solvers:** CG (with steepest descent, Jacobi and SOR as the foils). **Status:** the application runs, with six studies and an animation. Tracked in
[#54](https://github.com/stillwater-sc/mp-iterative/issues/54).

## What

A hot chip sits under a thermal interface layer, a copper base and a row of copper fins in still air. Two hot spots in the die produce heat; the fin tips are held at ambient. We want the steady temperature: $-\nabla\cdot(k\nabla T)=q$. A finite-volume grid turns this into a symmetric positive definite (SPD) system with five entries per row.

## Why a Krylov method

This is the gentle start. In 2D a sparse direct solver is perfectly good, so nobody *needs* a Krylov method here. What the problem teaches is why CG beats the stationary methods already in this repository. One sweep of Jacobi or Gauss-Seidel moves information one cell; so does one CG iteration. But CG combines everything it has seen so far in the best possible way, and needs about $\sqrt{\kappa}$ iterations where Jacobi needs about $\kappa$.

## How

CG minimizes the energy norm of the error over the growing space $\mathrm{span}\{b, Ab, A^2b, \dots\}$, with a three-term recurrence that stores four vectors. Without a preconditioner, CG misses $10^{-8}$ within 3000 iterations. With the diagonal (Jacobi) preconditioner it takes 338.

Here is what that is worth against the methods CG replaced, on the same $48^2$ grid, to the same residual of 1e-8:

| method | iterations | relative to CG |
|---|---|---|
| Jacobi | 74,854 | 221 |
| steepest descent, Jacobi preconditioner | 74,860 | 221 |
| Gauss-Seidel | 37,442 | 111 |
| SOR, $\omega=1.9$ | 2,012 | 6.0 |
| SOR, $\omega=1.95$, the best of six | 844 | 2.5 |
| CG, Jacobi preconditioner | 338 | 1 |

Steepest descent uses the same residual, the same preconditioner and the best step length, and is no better than
Jacobi. What it lacks is memory: CG makes each direction conjugate to the earlier ones. SOR comes close only
with the right $\omega$, and at $\omega=1.99$ it needs 1,950. CG has nothing to tune.

![Error against iteration for CG, SOR, Gauss-Seidel, Jacobi and steepest descent](../img/applications/heat_sink_2d_solvers.png)

Each line ends where the residual reaches 1e-8. The iteration axis is logarithmic: each step to the right is ten times the work.

## How the solution evolves

Heat enters at the two hot spots and spreads one cell per iteration. At iteration 22 the die is only half warm. The plateau across the copper forms between iterations 22 and 69; after that CG only polishes. The residual *rises* above 1 on the way: CG minimizes the energy norm of the error, not the residual.

<video controls muted playsinline preload="none" width="1280" height="720" style="width: 100%; height: auto" poster="../img/applications/heat_sink_2d_iterates.png" src="../img/applications/heat_sink_2d_iterates.mp4" aria-label="CG on the heat sink in double and in float, side by side: temperature, error in each cell, and error against iteration"></video>

[Every iterate in `double` and in `float`](../img/applications/heat_sink_2d_iterates.mp4) (24 seconds, no sound). Pause it and step through. The first
100 iterations have a frame each, the rest every second one.

- **Up to about iteration 200 the two runs are the same**, to the eye and on the error curve. The arithmetic does not matter yet; what is missing is
  information, which CG gathers one iteration at a time.
- **Then `float` stops**, with an error of 1e-5. What is left is smooth: every cell is a little too cold, the die most and the fin
  tips least. No picture of the temperature shows it. `double` goes on to 1e-14.
- **The error does not shrink evenly.** Around iteration 240 it is a patchwork, too warm here and too cold there, with pale lines where it
  changes sign.

## Where the numerics get hard

- **Conductivity jumps.** $k$ runs from 0.026 W/mK (air) to 400 (copper), a contrast of 15,000. The matrix entries inherit it, and plain CG pays for it. The diagonal preconditioner removes nearly all of that cost, as the table below shows.
- **Small sums of large terms.** In copper the temperature is almost flat, so $Ax$ subtracts nearly equal numbers. The rounding error of $Ax$ is relative to $\|A\|\|x\|$, not to $\|b\|$, and it sets the lowest residual a type can reach.
- **Lost conjugacy.** Rounding makes the search directions drift from $A$-conjugate, and CG spends extra iterations repairing the damage.

## What each number type achieves

2,304 unknowns, 11,328 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-04 | 1.7e-04 | 2.7e-05 |
| `posit<32,2>` | not reached | 1.3e-05 | 1.3e-05 | 2.7e-06 |
| `bposit<32,6,5>` | not reached | 8.6e-05 | 8.6e-05 | 1.3e-05 |
| `takum<32>` | not reached | 2.9e-05 | 2.9e-05 | 4.4e-06 |
| `takum_log<32>` | not reached | 3.0e-05 | 3.0e-05 | n/a |
| `lns<32,23>` | not reached | 1.4e-04 | 1.4e-04 | n/a |
| `cfloat<40,8>` | not reached | 6.6e-07 | 6.6e-07 | 9.4e-08 |
| `posit<40,2>` | not reached | 5.8e-08 | 5.8e-08 | 1.2e-08 |
| `bposit<40,6,5>` | not reached | 3.0e-07 | 3.0e-07 | 4.6e-08 |
| `takum<40>` | not reached | 8.9e-08 | 8.9e-08 | 2.1e-08 |
| `takum_log<40>` | not reached | 1.0e-07 | 1.0e-07 | n/a |
| `lns<40,31>` | not reached | 2.4e-07 | 2.4e-07 | n/a |
| `cfloat<48,11>` | 340 | 8.7e-09 | 8.7e-09 | 8.1e-09 |
| `posit<48,2>` | 338 | 8.4e-09 | 4.3e-10 | 4.2e-10 |
| `bposit<48,6,5>` | 338 | 9.1e-09 | 3.3e-09 | 3.4e-09 |
| `takum<48>` | 338 | 8.4e-09 | 6.8e-10 | 9.4e-11 |
| `takum_log<48>` | 338 | 8.4e-09 | 7.4e-10 | n/a |
| `lns<48,36>` | 340 | 8.7e-09 | 8.7e-09 | n/a |
| `posit<56,2>` | 338 | 8.4e-09 | 1.7e-12 | 1.7e-12 |
| `bposit<56,6,5>` | 338 | 8.4e-09 | 1.3e-11 | 1.3e-11 |
| `takum<56>` | 338 | 8.4e-09 | 1.6e-12 | 3.7e-13 |
| `double` | 338 | 8.4e-09 | 2.9e-13 | 1.0e-13 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

## Convergence, and where it stops

![Error and residual against iteration for five number types](../img/applications/heat_sink_2d_precision.png)

The same runs with a tolerance no type can reach, so that each goes on to the end of its precision.

- **Low precision does not slow CG down here. It stops it.** All five types follow the same curve, and each leaves it
  at its own floor. Fewer bits do not cost iterations; they cost the last digits.
- **CG does not notice.** It never computes $b-Ax$ but updates its residual, and that one (dashed) goes on falling
  long after the true one has stopped. In `float` CG believes in 1e-14 when the truth is 4e-4. A solver that trusts the updated residual reports
  success. MTL5's CG computes the true residual when it seems to have converged, and restarts from it: those are the vertical
  jumps.
- **The error can be much smaller than the residual**, here by a factor of 8 to 22 at the end.

The floors differ a little from the table's, because a run with another tolerance restarts at other iterations.

## Is it right?

With uniform conductivity and a heat source chosen so that $T=(1+3x^2-2x^3)(1-y^2)$, the answer is known. The error falls by
four when the grid is refined by two, the second order the scheme promises, and the iterations double, as
$\sqrt{\kappa}$ predicts:

| grid | largest error | order | CG iterations to 1e-12, no preconditioner |
|---|---|---|---|
| 16² | 2.3e-3 | | 77 |
| 32² | 5.8e-4 | 1.98 | 157 |
| 64² | 1.4e-4 | 1.99 | 319 |
| 128² | 3.6e-5 | 2.00 | 646 |

## How much does the material contrast cost?

Copper solids, with air made less and less conductive, iterations to 1e-8, and the lowest residual as defined above:

| contrast | CG in double, no preconditioner | CG + Jacobi, double | CG + Jacobi, `posit<48,2>` | lowest residual, `posit<40,2>` |
|---|---|---|---|---|
| 1 | 260 | 257 | 257 | 1.5e-8 |
| 10 | 382 | 287 | 287 | 3.1e-8 |
| 100 | 692 | 310 | 310 | 3.3e-8 |
| 1e4 | 2,349 | 312 | 312 | 5.3e-8 |
| 1e6 | 3,547 | 312 | 312 | 4.4e-8 |

We expected contrast to make the problem hard. With the diagonal preconditioner it does not: a millionfold contrast costs 21% more
iterations, and raises the floor of `posit<40,2>` about threefold. The grid is what makes the system hard.

## Which sums need to be exact?

CG adds up products in two places: the rows of $Ax$, five terms each, and two dot products over all unknowns. A quire
can go in either. Lowest residual, defined as in the first table:

| type | neither | dot products only | $Ax$ only | both |
|---|---|---|---|---|
| `posit<32,2>` | 1.3e-5 | 1.4e-5 | 2.6e-6 | 2.7e-6 |
| `cfloat<40,8>` | 6.6e-7 | 2.5e-7 | 9.5e-8 | 9.4e-8 |
| `posit<40,2>` | 5.8e-8 | 4.1e-8 | 1.3e-8 | 1.3e-8 |
| `posit<48,2>` | 4.3e-10 | 4.3e-10 | 4.2e-10 | 4.2e-10 |

**It is the short sums that matter, not the long ones.** An exact $Ax$ gives all of the gain, and exact dot products next to
it add nothing. An error in a dot product only makes a step a little too long or too short, and CG corrects that later. An error in $Ax$
goes straight into the residual. A fused multiply-add, one rounding per term in place of two, changes little in either place.

For hardware that is good news: an exact sum of five terms needs fewer guard bits than one of any length. What it saves in
area has not been measured. At 48 bits neither is needed on this problem.

## How few bits does the preconditioner need?

An incomplete Cholesky factorization, IC(0), keeps the Cholesky factor $L$ only where $A$ has entries. In double it takes CG from 338
iterations to 102. For that it has to store a second matrix, and solve with $L$ and $L^T$ in every iteration. Both could be done in few
bits, and they turn out to need very different numbers of them:

![CG iterations against the bits used to store and to apply the IC(0) factor](../img/applications/heat_sink_2d_ic0.png)

**Storing the factor takes 8 bits; applying it takes 24 to 32.** CG in double, to 1e-8, with $L$ computed in double and rounded to the storage type (rows),
and the triangular solves in the type of the column:

| stored in | `posit<8,1>` | `posit<16,2>` | `posit<24,2>` | `float` | double |
|---|---|---|---|---|---|
| `posit<4,0>` | 298 | 164 | 140 | 139 | 137 |
| `posit<5,1>` | 294 | 144 | 125 | 115 | 113 |
| `posit<6,1>` | 324 | 158 | 127 | 127 | 125 |
| `posit<8,1>` | 299 | 128 | 109 | 101 | **101** |
| `posit<8,2>` | 295 | 122 | 101 | 101 | **101** |
| `cfloat<8,4>` | 305 | 128 | 110 | 101 | **101** |
| `posit<12,2>` | 315 | 123 | 112 | 102 | 102 |
| double | 299 | 123 | 102 | 102 | 102 |

- **A rounded factor is still a good preconditioner.** $\tilde L\tilde L^T$ is symmetric and positive definite whatever the rounding did to
  $L$, and applied accurately it is the same operator in every iteration. That is all CG asks for. It never needed $\tilde L\tilde L^T$ to be exactly IC(0),
  which is itself only a rough guess at $A$.
- **Rounded arithmetic is another matter.** Now each application makes new errors, which depend on the residual it is given. The preconditioner is no
  longer one fixed matrix, as CG assumes. In 8 bits hardly anything is left of the gain over the diagonal. Flexible CG, which allows the preconditioner to
  change, did not win the iterations back in a prototype, except for some of them in 8 bits.
- **At equal width the family matters little.** Applied in 16 bits, the factor in `posit<8,1>` takes 128 iterations with `posit<16,2>`, 132 with
  `cfloat<16,5>` and 129 with `takum<16>`. In 24 bits it takes 109, 117 (`cfloat<24,8>`) and 109.

**Scale first.** The entries of $A$ run from 0.026 to 2,000, and the small formats have their digits near 1. The table is for $SAS$, where $S$ holds the
powers of two that bring the diagonal to between 1/2 and 2: exact, and one addition to the exponent per unknown. Without it, `posit<4,0>` and `posit<5,1>` fail
as storage, `posit<8,1>` takes 118 iterations in place of 101, and no arithmetic in 8 bits gets there within five times double's iterations.

On finer grids the picture gets sharper. Iterations to 1e-8:

| preconditioner | 48² | 96² | 192² |
|---|---|---|---|
| diagonal | 338 | 680 | 1,418 |
| IC(0) in double | 102 | 204 | 418 |
| stored in `posit<8,1>`, applied in double | 101 | 204 | 412 |
| stored in `posit<8,1>`, applied in `float` | 101 | 204 | 412 |
| stored in `posit<8,1>`, applied in `posit<24,2>` | 109 | 205 | 413 |
| stored in `posit<8,1>`, applied in `posit<16,2>` | 128 | 244 | 516 |
| stored in `posit<8,1>`, applied in `posit<8,1>` | 299 | 918 | fails |
| stored in `posit<5,1>`, applied in double | 113 | 201 | 382 |

Five bits even beat double at 192². That is luck of the rounding, not a law: at 48² they lose. Applied in 8 bits, IC(0) is already worse
than the diagonal at 96².

What would it save? The values a whole solve moves at 192², without column indices. This is calculated from the operation counts, for a machine that reads
$L$ in its storage format; the emulation here unpacks it first:

| solve | preconditioner | iterations | value traffic | relative |
|---|---|---|---|---|
| double | diagonal | 1,418 | 10.9 GB | 1 |
| `posit<48,2>` | diagonal | 1,419 | 8.2 GB | 0.75 |
| double | IC(0) in double | 418 | 3.7 GB | 0.34 |
| `posit<48,2>` | IC(0) in `posit<48,2>` | 419 | 2.8 GB | 0.26 |
| `posit<48,2>` | stored in `posit<8,1>`, applied in `posit<24,2>` | 414 | 2.4 GB | 0.22 |

Most of the gain is IC(0) itself. Eight-bit storage takes another 15% off a solve in `posit<48,2>`, because the factor is only one of the things CG
reads. And IC(0) has a cost this table does not show: each unknown in a triangular solve waits for its neighbours, while the diagonal
preconditioner does them all at once.

## Mixed-precision opportunities

- This is the clearest quire demonstration at 40 bits: `posit<40,2>` stalls at 5.8e-8 with ordinary accumulation, and with a quire it stops after 342 iterations at 1.25e-8, just above the tolerance.
- At 48 bits both formats finish in double's iteration count on this grid, and `posit<48,2>` can go 20 times lower than `cfloat<48,11>`.

Iterations when double computes the residuals around solves wholly in low precision, with the diagonal preconditioner, against
338 for double throughout. "Fails" means not within five times that.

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
| `posit<24,2>` | 750 |
| `bposit<24,6,5>` | 676 |
| `takum<24>` | 711 |
| `takum_log<24>` | 765 |
| `lns<24,15>` | 698 |
| `posit<32,2>` | 615 |
| `float` | 588 |

**Hardware candidate:** A 5-term fused dot product (or a small quire) in 40-bit posit feeding a 48-bit vector unit. The dot products can stay ordinary.
For the preconditioner, an 8-bit memory that feeds 24-bit arithmetic. See [hardware opportunities](hardware.md).

## What a run costs

Before a long run in an emulated type, estimate it: double's iteration count, times the operations of one iteration, times the
speed of the arithmetic ([the cost model](cost-model.md)). `--study cost` does that and then runs the solve. On one core of
an i7-12700K, to 1e-8:

| grid | unknowns | type | iterations (double) | estimate | measured | measured, quire in $Ax$ |
|---|---|---|---|---|---|---|
| 48² | 2,304 | `posit<48,2>` | 338 (338) | 1.0 s | 1.1 s | 2.3 s |
| 96² | 9,216 | `posit<48,2>` | 681 (680) | 7.7 s | 8.3 s | 18 s |
| 192² | 36,864 | `posit<48,2>` | 1,419 (1,418) | 64 s | 68 s | 153 s |
| 192² | 36,864 | `posit<56,2>` | 1,418 (1,418) | 69 s | 81 s | 176 s |
| 192² | 36,864 | `takum<48>` | 1,420 (1,418) | 18 s | 25 s | 43 s |

Twice the grid is eight times the time: four times the unknowns and twice the iterations. Per iteration, posits with ordinary sums took 7 to 22%
longer than the model says, and with a quire 1 to 13% less. `takum<48>` took 39 to 48% longer.
Its quire was timed later than the others, with a version of Universal in which all quires are about four times as fast.

## Does the answer hold on a finer grid?

The floor rises with the grid, because $\|A\|\|x\|/\|b\|$ does. The final residual, with at most 1.5 times double's iterations; bold is at or below 1e-8:

| type | 48² | 96² | 192² |
|---|---|---|---|
| `posit<40,2>` | 6.6e-8 | 1.9e-7 | 1.3e-6 |
| `posit<40,2>`, quire in $Ax$ | 1.3e-8 | 3.8e-8 | 1.2e-7 |
| `cfloat<48,11>` | **8.7e-9** | 2.3e-8 | 9.3e-8 |
| `cfloat<48,11>`, quire in $Ax$ | **7.5e-9** | 1.3e-8 | 4.6e-8 |
| `takum<48>` | **8.4e-9** | **7.1e-9** | **8.0e-9** |
| `posit<48,2>` | **8.4e-9** | **7.1e-9** | **7.5e-9** |
| `posit<56,2>` | **8.4e-9** | **9.7e-9** | **9.6e-9** |

**This is where 48-bit posits and takums pull ahead of a 48-bit IEEE-style float.** On the small grid all three pass. Two refinements later
`cfloat<48,11>` misses by a factor of nine, and not even a quire in $Ax$ saves it, while the tapered formats still finish in double's iteration
count. They spend fewer bits on the exponent of numbers near 1, which leaves more for the digits. How much finer a grid 48 bits can take was not measured.

## Try it

The application is built by default. Without options it solves the standard case in double and
reports the hottest spot:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j --target heat_sink_2d
export MTL5_NUM_THREADS=1
app=./build/applications/krylov/heat_sink_2d/heat_sink_2d
$app
$app --type "posit<40,2>" --matvec quire --trace history.csv    # every iterate's residual and errors
$app --type float --iterates iterates.csv                       # every temperature field
$app --k-interface 1 --fins 8 --grid 96                         # worse paste, more fins
$app --study solvers                                            # also: order, contrast, accumulators, cost
$app --study accumulators --type "posit<40,2>"                  # one type; all of them take minutes
$app --precond ic0 --ic0-store "posit<8,1>" --ic0-work "posit<24,2>"
$app --study precond                                            # half a minute; --ic0-store, --ic0-work narrow it
$app --study cost --grid 96 --type "posit<48,2>"                # estimated and measured time
$app --help
scripts/plot_convergence.py build/ docs/img/applications/ heat_sink_2d    # the three graphs
scripts/animate_iterates.py build/ docs/img/applications/ heat_sink_2d    # the animation; needs ffmpeg
```

The probes compare more types:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe heat_sink_2d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine heat_sink_2d
```

## Questions to explore

- **More fins, or a poorer interface**: which cools the die more, and which changes the iteration count?
- **SOR against the grid**: does the best $\omega$ stay at 1.95?
- **The trace with a quire in $Ax$**: the residual of `posit<40,2>` stops lower. Does the error?
- **IC(0) from 4 bits**: `--ic0-store "posit<4,0>"` still beats the diagonal more than twofold. What does it do with `--k-air 1e-4`?
- **A 384² grid**: does `posit<48,2>` still reach 1e-8? Estimate the time first.

Next: [2D recirculating flow: the nonsymmetric solver bake-off](double-glazing-2d.md)
