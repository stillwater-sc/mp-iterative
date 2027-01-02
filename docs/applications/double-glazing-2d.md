# 2D recirculating flow: the nonsymmetric solver bake-off

![How the solution takes shape](../img/applications/double_glazing_2d.png)

**Solvers:** GMRES(m), flexible GMRES, BiCG, CGS, BiCGSTAB, BiCGSTAB(ell), IDR(s), QMR, TFQMR. **Status:** application with its test cases and an animation. Tracked in
[#55](https://github.com/stillwater-sc/mp-iterative/issues/55).

## What

Air between two window panes circulates and carries heat from the warm pane to the cold one: $-\varepsilon\nabla^2u + \mathbf{w}\cdot\nabla u = 0$ with a rotating wind $\mathbf{w}$ and $\varepsilon = 1/200$. This is the classic "double glazing" test. Upwind differences keep the solution free of wiggles and make the matrix nonsymmetric.

## Why a Krylov method

Once the matrix is not symmetric, CG no longer works: run on this system it diverges. There is no method that is both optimal and short-recurrence (the Faber-Manteuffel theorem), so eight different compromises exist. This second 2D problem puts all of them on one picture you can still look at.

## How

GMRES keeps every direction and minimizes the residual, at growing cost, so it is restarted. BiCG, CGS and QMR use a second, "shadow" sequence and give up optimality. BiCGSTAB, BiCGSTAB(ell), IDR(s) and TFQMR smooth or stabilize that idea. With ILU(0) all eight reach $10^{-8}$ in double (10 cycles of BiCGSTAB(4), 45 iterations of BiCGSTAB, 150 of GMRES(30)). Without it, GMRES(30), BiCG, CGS, QMR and TFQMR all fail within 3000 iterations, while BiCGSTAB takes 500.

## How the solution evolves

At iteration 1 only the hot wall is warm. By iteration 9 GMRES has carried heat around the outside of the vortex; the well-mixed centre fills in last, between iterations 28 and 69.

<video controls muted playsinline preload="none" width="1280" height="720" style="width: 100%; height: auto" poster="../img/applications/double_glazing_2d_iterates.png" src="../img/applications/double_glazing_2d_iterates.mp4" aria-label="GMRES(30) on the double glazing problem with ILU(0) in double and in 8-bit posits, side by side: temperature, error in each cell, and error against iteration"></video>

[Every iterate with ILU(0) in `double` and in `posit<8,2>`](../img/applications/double_glazing_2d_iterates.mp4) (24 seconds, no sound). The solve
itself is in double in both, without a tolerance. The first 90 iterations have a frame each, the rest every third one.

- **Eight bits cost time, not accuracy.** The rounded preconditioner needs 567 iterations to $10^{-8}$ instead of 150, but its error keeps
  falling. In the heat sink's film, where the *solve* is in `float`, the error stops at 1e-5.
- **The rounding is visible at first.** Around iteration 8 the temperature is ragged along the hot wall. GMRES smooths it out.
- **The centre comes last.** The wind carries heat around the rim; only diffusion, which is weak, brings it across the closed streamlines.
  At iteration 45 the centre is right to 0.04 with ILU(0) in double and to 0.2 in 8 bits.
- **Restarts make stairs.** After most of them GMRES hardly moves for a while: it has forgotten its directions. Twice, before iterations 270
  and 330, the error of the 8-bit run even doubles. GMRES makes a residual small, not the error.

## Eight solvers on one system

Iterations to $10^{-8}$ in double on 48² cells, and in brackets the products with $A$ or $A^T$, which is what
an iteration of one solver costs against another's. "No" means not within 3000 iterations.

| solver | no preconditioner | diagonal | ILU(0) | largest residual on the way, ILU(0) |
|---|---|---|---|---|
| GMRES(30) | no | no | 150 (155) | 1 |
| BiCG | no | no | 70 (140) | 120 |
| CGS | no | no | 56 (112) | 7,300 |
| BiCGSTAB | 500 (1000) | 393 (786) | 45 (90) | 1 |
| BiCGSTAB(4) | 126 (1008) | 98 (784) | 10 (80) | 1 |
| IDR(4) | 719 (719) | 613 (613) | 66 (66) | 1 |
| QMR | no | no | 69 (138) | 1 |
| TFQMR | no | no | 61 (122) | 1 |

- **The preconditioner decides more than the solver.** With ILU(0) every method works. IDR(4) needs the fewest products.
- **Stronger convection is not harder here.** From $\varepsilon = 1/10$ to $1/2000$ GMRES goes from 133 iterations to a peak of 179 at 1/50,
  and back to 126. Upwind differences add diffusion of their own, and ILU(0) fits a matrix that mostly looks upstream. What does grow
  is the residual of CGS on the way: from 18 to 2.6 million times the first one.
- **A longer memory pays.** GMRES needs 559 iterations with a restart of 5, 150 with 30, 79 with 50, and 58 from 75 on, when it no longer
  restarts. Its dot products stay between 1,675 and 2,325 throughout: the price of a long restart is storage.

## Convergence

![Error and residual against iteration for five number types](../img/applications/double_glazing_2d_convergence.png)

- **The restarts show.** GMRES knows only an estimate of its residual between restarts (dashed), and replaces it by the true one every
  30 iterations. At the floor that gives the saw-tooth: each cycle believes in progress that the restart takes back.
- **The iterations do not depend on the type.** Down to its own floor, every type stays with double.
- **Error and residual fall in different steps.** From iteration 56 to 60 the error drops twelvefold, the residual by less than two.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Nonnormality.** Eigenvalues no longer predict convergence; transient growth does.
- **Restart stagnation.** GMRES(30) forgets its past every 30 steps.
- **Irregular residuals.** BiCG and CGS residuals jump by orders of magnitude, and each peak leaves rounding error of its own size behind.
- **Near-breakdowns.** The scalars $\rho$ and $\omega$ are dot products that can come close to zero; their *relative* accuracy decides the next step.
- **Loss of orthogonality** in GMRES's modified Gram-Schmidt.

## What each number type achieves

2,304 unknowns, 11,328 matrix entries, `gmres`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.1e-06 | 1.1e-06 | 6.9e-07 |
| `posit<32,2>` | not reached | 1.1e-07 | 1.1e-07 | 4.8e-08 |
| `bposit<32,6,5>` | not reached | 5.8e-07 | 5.8e-07 | 3.4e-07 |
| `takum<32>` | not reached | 2.4e-07 | 2.4e-07 | 1.3e-07 |
| `takum_log<32>` | not reached | 2.8e-07 | 2.4e-07 | n/a |
| `lns<32,23>` | not reached | 1.0e-06 | 1.0e-06 | n/a |
| `cfloat<40,8>` | 152 | 6.3e-09 | 5.2e-09 | 2.6e-09 |
| `posit<40,2>` | 149 | 9.9e-09 | 4.3e-10 | 1.9e-10 |
| `bposit<40,6,5>` | 151 | 7.3e-09 | 2.6e-09 | 1.3e-09 |
| `takum<40>` | 149 | 9.3e-09 | 1.0e-09 | 5.2e-10 |
| `takum_log<40>` | 149 | 9.7e-09 | 9.6e-10 | n/a |
| `lns<40,31>` | 152 | 6.6e-09 | 3.7e-09 | n/a |
| `cfloat<48,11>` | 150 | 6.8e-09 | 1.8e-10 | 8.4e-11 |
| `posit<48,2>` | 150 | 6.8e-09 | 1.8e-12 | 7.1e-13 |
| `bposit<48,6,5>` | 150 | 6.8e-09 | 1.0e-11 | 5.2e-12 |
| `takum<48>` | 150 | 6.8e-09 | 3.9e-12 | 2.0e-12 |
| `takum_log<48>` | 150 | 6.8e-09 | 3.7e-12 | n/a |
| `lns<48,36>` | 150 | 6.8e-09 | 1.2e-10 | n/a |
| `posit<56,2>` | 150 | 6.8e-09 | 7.4e-15 | 2.9e-15 |
| `bposit<56,6,5>` | 150 | 6.8e-09 | 4.3e-14 | 2.0e-14 |
| `takum<56>` | 150 | 6.8e-09 | 1.5e-14 | 7.6e-15 |
| `double` | 150 | 6.8e-09 | 2.3e-15 | 8.8e-16 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

## Mixed-precision opportunities

### How few bits the preconditioner needs depends on the solver

![Iterations with ILU(0) in 8 to 48 bits, for eight solvers](../img/applications/double_glazing_2d_ilu0.png)

The solve is in double; only ILU(0) is factored and applied in a `posit<n,2>`. Each case ran nine times, for winds that differ by parts
in $10^9$, on 48² cells and with at most five times double's iterations. The numbers are medians of the runs that converged.

- **GMRES takes 8 bits on this grid**, IDR(4) 12, BiCGSTAB 16 and BiCGSTAB(4) 20, if all nine runs are to converge.
- **CGS and TFQMR need 32 bits, BiCG 40 and QMR 48.** BiCG and QMR fail even with ILU(0) in `float`. BiCG's two sequences stay
  biorthogonal only while the solve with $M$ and the solve with $M^T$ are exact transposes of each other, and the same in every
  iteration. Rounding makes them slightly inconsistent, and the short recurrences never look back to correct it.

So a unit for low-precision triangular solves belongs beside GMRES or IDR(s). With BiCG or QMR it would need nearly full precision.

### On a finer grid the preconditioner needs more bits, the rest of the solve does not

![Iterations against the grid with ILU(0) in 12 to 32 bits, for three solvers](../img/applications/double_glazing_2d_grids.png)

Again only ILU(0) is in low precision, and "fails" means that most runs do not converge within five times double's iterations. Medians of
five runs; one for GMRES on 192² and for each number on 384².

- **IDR(4) and BiCGSTAB need more bits on every finer grid.** With IDR(4), 12 bits work up to 48² cells, 16 up to 192², and 20 still on 384²,
  at 1.5 times double's iterations. That is about two bits for each halving of the cells.
- **24 bits cost IDR(4) about 15% at most**, up to 384². BiCGSTAB is more sensitive: 1.3 times double on 192² and 1.7 times on 384²,
  where 20 bits fail.
- **GMRES(30) goes the other way.** On 24² cells it converges before its first restart, and 12 bits cost 3.4 times the iterations. On 192² ILU(0) in 12 bits costs 12% more iterations, and 8 bits 3.6 times. But double itself needs 5,560
  there, against 491 for IDR(4). Our reading, not tested: the restarts already cost so much that rounding adds little.
- **Tolerance is not speed.** On 192², IDR(4) with ILU(0) in 16 bits takes 1,968 iterations, four times its best, and still a third of
  the 5,819 that GMRES(30) takes with the same preconditioner.
- **8 bits were lucky on 48².** Without the limit of five times, in single solves with `--precond-type "posit<8,2>" --max-iterations 40000`,
  GMRES(30) needs 978 iterations instead of 27 on 24² cells, 567 instead of 150 on 48², and 4,532 instead of 661
  on 96². It gets there on every grid, at a price that is hard to predict. IDR(4) and BiCGSTAB fail in 8 bits
  on all four, within the limit.

The whole solve in one type, preconditioner included, is another matter. Iterations relative to double's, medians of five runs:

| type | IDR(4), 24² | 48² | 96² | 192² | BiCGSTAB, 24² | 48² | 96² | 192² |
|---|---|---|---|---|---|---|---|---|
| `cfloat<40,8>` | 1.03 | 1.06 | 1.13 | 1.09 | 1.00 | 1.07 | 1.05 | 1.08 |
| `posit<40,2>` | 1.03 | 1.02 | 1.08 | 1.05 | 1.00 | 1.04 | 1.04 | 1.06 |
| `posit<48,2>` | 1.00 | 1.00 | 1.00 | 1.01 | 1.00 | 1.02 | 1.01 | 1.03 |
| `posit<32,2>` | 1.2e-07 | 1.0e-07 | 9.3e-08 | 1.1e-07 | 1.0e-07 | 8.8e-08 | 8.2e-08 | 8.9e-08 |
| `float` | 1.6e-06 | 1.3e-06 | 2.2e-06 | 3.0e-06 | 1.3e-06 | 1.1e-06 | 1.0e-06 | 9.3e-07 |

The last two never reach $10^{-8}$; the table gives their residual after five times double's iterations. **It hardly moves with the grid**, so 40 bits are enough for this
tolerance on all four grids and 32 on none. GMRES(30) behaves the same up to 96².

For hardware this splits the design: the width of the vector unit follows from the tolerance, that of the triangular solve from the size of
the problem. A fixed 16-bit triangular solver suits small grids, or blocks of a large one.

### Flexible GMRES forgives a rounded solve, but not rounded factors

ILU(0) in few bits is wrong in two ways. Its factors are rounded once, which makes another preconditioner, but a fixed and linear one. Each
triangular solve rounds again, and that is not a linear operator at all: what it does to a sum is not the sum of what it does to the terms.

GMRES builds its solution as $M^{-1}(Vy)$ and relies on just that. Flexible GMRES keeps the vectors $Z=M^{-1}V$ that it really
computed with, and takes $Zy$. The page's other GMRES is MTL5's, with $M$ on the left. The flexible form needs it on the right, so the fair
comparison is with GMRES on the right, which differs from it in this one line.

Iterations to $10^{-8}$ with a restart of 100, medians of five runs, one on 192². "No" means not within 20,000. In the column "factors only" ILU(0) is
computed in the type and applied in double, with GMRES on the right.

| cells | ILU(0) in | GMRES, left | GMRES, right | flexible | factors only |
|---|---|---|---|---|---|
| 24² | `posit<6,2>` | no | 859 | 47 | 36 |
| 24² | `posit<8,2>` | 554 | 206 | 34 | 31 |
| 24² | `posit<12,2>` | 92 | 81 | 27 | 27 |
| 24² | `double` | 27 | 27 | 27 | |
| 48² | `posit<6,2>` | no | 1,772 | 164 | 92 |
| 48² | `posit<8,2>` | 1,566 | 446 | 78 | 72 |
| 48² | `posit<12,2>` | 214 | 166 | 58 | 57 |
| 48² | `double` | 58 | 58 | 58 | |
| 96² | `posit<6,2>` | no | no | no | 3,262 |
| 96² | `posit<8,2>` | 2,654 | 1,086 | 498 | 589 |
| 96² | `posit<12,2>` | 501 | 410 | 338 | 299 |
| 96² | `double` | 302 | 295 | 295 | |
| 192² | `posit<8,2>` | 17,681 | 8,932 | 7,684 | 6,271 |
| 192² | `posit<12,2>` | 2,701 | 2,010 | 1,913 | 1,912 |
| 192² | `double` | 2,386 | 1,961 | 1,961 | |

- **On small grids the rounded solves are the whole trouble.** Up to 48² the 8-bit *factors* cost at most a quarter more iterations. It is
  applying them in 8 bits that costs GMRES a factor of 8 to 27, and flexible GMRES gets nearly all of it back. With 12 bits it is as fast as in double.
- **On large grids it is the factors.** On 192² the 8-bit factors alone triple the iterations, and no form of GMRES can repair a worse preconditioner.
  With 12 bits they still cost nothing there.
- **It goes below 8 bits, on small grids.** 6 bits converge up to 48².
- **A long cycle is what makes it pay.** With a restart of 30 the flexible form takes 2,909 iterations on 96² in 8 bits, against 3,347 on the right and 5,016
  on the left: the restarts have become the larger loss.
- **The price is a second basis, but a narrow one.** Stored in double, $Z$ doubles the memory. For the same memory a restart of 50 takes
  1,254 iterations on 96² in 8 bits, more than the 1,086 of GMRES(100) on the right. But each $Z_j$ comes out of the 8-bit solve, so it *is*
  8-bit numbers times one power of two. Kept that way it adds an eighth to the memory, not all of it again. A test checks that they fit; the
  prototype still stores them in double.

### Every solver takes 8-bit factors, if it applies them in double

What GMRES needs the flexible form for, the others can have too, by not rounding in the triangular solves. Iterations on 48² cells with
ILU(0) factored in 8 or 6 bits and applied in double (`--precond-apply double`), one run each:

| solver | all in double | 8-bit factors | 6-bit factors | bits it needs to apply them as well |
|---|---|---|---|---|
| GMRES(30) | 150 | 203 | 433 | 8 |
| BiCG | 70 | 75 | 102 | 40 |
| CGS | 56 | 66 | 123 | 32 |
| BiCGSTAB | 45 | 54 | 69 | 16 |
| BiCGSTAB(4) | 10 | 14 | 17 | 20 |
| IDR(4) | 66 | 86 | 104 | 12 |
| QMR | 69 | 75 | 101 | 48 |
| TFQMR | 61 | 64 | 123 | 32 |

- **This confirms why BiCG and QMR are so demanding.** They do not need accurate factors. They need the solves with $M$ and $M^T$ to be exact
  transposes, and 8-bit factors in double arithmetic are.
- **It is the heat sink's result again**: [store in 8 bits](heat-sink-2d.md), compute in more. A machine that keeps the factors in 8 bits and widens them on
  the way to the arithmetic would read an eighth of their values from memory. The program shows what that does to the iterations, not to
  the traffic: it holds the rounded factors in double. On 96² IDR(4) takes 249 iterations that way, against 174, where 8 bits throughout fail.

### An exact accumulator helps BiCG and CGS a little

The epic expected exact dot products to rescue the methods whose scalars come close to zero. One run each cannot tell: change the last digits
and the count changes by half. Runs out of nine that reach $10^{-8}$ within three times double's iterations, by the solver's own
residual test, all arithmetic in the type:

| solver | type | all sums naive | dots in a quire | $Ax$ in a quire | both |
|---|---|---|---|---|---|
| BiCG | `cfloat<40,8>` | 4 | 5 | 5 | 8 |
| BiCG | `posit<40,2>` | 0 | 2 | 0 | 0 |
| BiCG | `posit<48,2>` | 6 | 9 | 8 | 9 |
| CGS | `cfloat<40,8>` | 6 | 8 | 8 | 9 |
| CGS | `posit<40,2>` | 8 | 9 | 8 | 9 |
| CGS | `posit<48,2>` | 9 | 8 | 9 | 9 |
| BiCGSTAB | all three | 9 | 9 | 9 | 9 |

- With both sums exact the methods get there as often or more often than without, but nine runs are few, and differences of one or two are chance.
- **It does not replace bits, or a better method.** No accumulator brings `posit<32,2>` to $10^{-8}$ with any of the three, and BiCGSTAB needs no help from 40 bits on.
- For BiCG `cfloat<40,8>` does better than `posit<40,2>`. Why is open.

### The rest of the solve

- With GMRES, ILU(0) in `posit<12,2>` costs 186 iterations instead of 150, and in 16 bits 150 to 153. Even `posit<8,2>` converges, in 567.
- The whole solve can run in `posit<20,2>` inside a double refinement loop: 213 inner iterations.
- In 40 bits both formats finish in double's iteration count, and `posit<40,2>` reaches a residual 12 times lower than `cfloat<40,8>`.

Iterations of GMRES(30) when only a part of the solve is in low precision, against 150 for double
throughout. "Fails" means not within five times that.

| type | preconditioner only | whole solve, refined in double |
|---|---|---|
| `posit<8,2>` | 567 | fails |
| `posit<12,2>` | 186 | fails |
| `bposit<12,6,2>` | 173 | fails |
| `takum<12>` | 199 | fails |
| `takum_log<12>` | 188 | fails |
| `lns<12,6>` | 206 | fails |
| `cfloat<16,5>` | 150 | fails |
| `posit<16,2>` | 153 | fails |
| `bposit<16,6,5>` | 185 | fails |
| `takum<16>` | 150 | fails |
| `takum_log<16>` | 152 | fails |
| `lns<16,10>` | 151 | fails |
| `posit<20,2>` | 145 | 213 |
| `bposit<20,6,5>` | 150 | fails |
| `takum<20>` | 145 | fails |
| `lns<20,13>` | 147 | fails |
| `posit<24,2>` | 150 | 148 |
| `bposit<24,6,5>` | 146 | 143 |
| `takum<24>` | 150 | 139 |
| `takum_log<24>` | 149 | 147 |
| `lns<24,15>` | 144 | 160 |
| `posit<32,2>` | 150 | 124 |
| `float` | 150 | 124 |

**Hardware candidate**, for grids of this size: a 12-bit triangular-solve engine beside a 40-bit posit orthogonalization unit with an exact accumulator. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 2,304 | 150 | 30.6 M | 2 s | 2 s | 5 s |
| 9,216 | 661 | 540.9 M | 35 s | 35 s | 90 s |
| 36,864 | 5,560 | 18.2 G | 19 min | 20 min | 51 min |

Measured with the application, `posit<48,2>` with naive sums takes 1.9 s for 2,304 unknowns and 36 s for 9,216. There, on 96² cells, all four types
that were tried still reach $10^{-8}$ in double's iterations: `posit<40,2>`, `cfloat<48,11>`, `posit<48,2>` and `takum<48>`.

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j --target double_glazing_2d
export MTL5_NUM_THREADS=1
app=./build/applications/krylov/double_glazing_2d/double_glazing_2d
$app --help
$app --solver bicgstab --type "posit<40,2>" --dot quire
$app --solver gmres --precond-type "posit<12,2>" --trace trace.csv --max-iterations 200
$app --study solvers --max-iterations 3000   # also order, peclet, restart, accumulators, precond, grids, flexible, cost
$app --study grids --grid 192 --solver idr_s --repeats 5   # some minutes
$app --study flexible --param 100 --repeats 5 --max-iterations 20000   # some minutes
$app --solver fgmres --param 100 --precond-type "posit<8,2>"
scripts/plot_double_glazing.py build/ docs/img/applications/
scripts/animate_iterates.py build/ docs/img/applications/ double_glazing_2d   # the animation; needs ffmpeg
```

The tables above that start from the prototype come from its probes:

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe
export MTL5_NUM_THREADS=1
./build/benchmarks/krylov/application_probe double_glazing_2d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine double_glazing_2d
cmake --build build -j --target application_convergence
scripts/plot_convergence.py build/ docs/img/applications/ double_glazing_2d
```

## Questions to explore

- **Central differences** instead of upwind: less diffusion, wiggles, and a matrix that is much further from triangular.
- **Better factors, same 8 bits**: factor in double and round the result once, or scale the matrix first. Do 8 bits then hold on 192²?
- **A flexible IDR(s)**: IDR(4) needs far fewer iterations than GMRES on large grids. Can it be taught the same trick?
- **Why does BiCG prefer `cfloat<40,8>` to `posit<40,2>`?** Follow the sizes of its scalars.
- **Residual replacement** in CGS: does it win back what the peaks cost?

Next: [3D reservoir: pressure in layered, channelled rock](reservoir-3d.md)
