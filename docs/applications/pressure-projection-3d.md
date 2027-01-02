# 3D pressure projection: a rising plume, thousands of solves

![How the solution takes shape](../img/applications/pressure_projection_3d.png)

**Solvers:** CG with Jacobi, SSOR, IC(0) and multigrid. **Status:** a full application, `pressure_projection_3d`, with studies, time steps and tests, tracked in
[#58](https://github.com/stillwater-sc/mp-iterative/issues/58).

## What

Every time step of an incompressible flow or smoke simulation ends with a projection: solve $\nabla^2p=\nabla\cdot\mathbf{u}^*$ and subtract the gradient so that no fluid is created. The box is closed, so the pressure is only defined up to a constant and the matrix is singular.

## What we learned

- **Project in 16 bits, several times per step.** CG with multigrid, all of it in `posit<16,2>`, leaves less than 1e-9 of the divergence it finds, in each of 100 time steps. It takes 22 iterations per step,
  where double takes 18. The divergence itself must be computed in double. [A hundred steps in few bits](#a-hundred-time-steps-in-few-bits)
- **On finer grids, ask less of each solve.** At 32 cells per side `posit<16,2>` and `cfloat<16,5>` cannot solve to 1e-2, but they can solve to 1e-1, more often. There `posit<16,2>` manages with ordinary
  sums, and `cfloat<16,5>` needs a quire. [Refinement on three grids](#on-finer-grids-ask-less-of-each-solve)
- **Never ask one solve for more than its type can give.** It does not stall, it destroys the flow: at a tolerance of 1e-6 `posit<20,2>` makes it diverge within 4 steps.
  [Lowest precision for each tolerance](#a-hundred-time-steps-in-few-bits)
- **Remove the constant if your right-hand side can leak.** With a net inflow of a thousandth CG fails, in `float` as in double. Without its mean it converges as if the box were closed.
  [Right-hand sides with a leak](#a-leak-breaks-cg-removing-the-constant-repairs-it)
- **A quire does not replace that.** Exact sums do not stop the drift along the constant. [Too many iterations](#too-many-iterations)
- **Multigrid first, precision second.** At 262,144 unknowns it does a quarter of the work of CG with Jacobi, and it runs in 12 bits. [Preconditioners](#how) and [their bits](#how-few-bits-does-the-preconditioner-need)
- **Start from the last pressure** when the tolerance is loose. At 1e-2 that about halves the iterations, at 1e-9 it saves 10%. [Warm starts](#warm-starts)

## Why a Krylov method

The projection typically dominates the run time of such a code, and runs once or more per step for thousands of steps. The previous pressure is a good first guess, which an iterative method can use and a direct method cannot. This is the *performance* application of the ten.

## How

**The model.** The box is cut into cubic cells. The pressure sits in the cells and the velocity on the faces between them. Each cell couples to the up to six fluid cells beside it
with $-1$, and has their number on the diagonal. Walls and solid cells simply have no coupling, so a sphere in the flow (`--obstacle`) changes neither the symmetry nor the free constant.

**The solver** is CG. It works on a singular system as long as $b$ stays orthogonal to the null space, here the constant vector. To make sure, the application takes the mean out of $b$, of
every $Ap$ and of every preconditioned residual (`--constant remove`, the default). That costs 30% more time with Jacobi, and 7% with multigrid. The sum is in the type of the solve, or exact, and its division
by the number of unknowns in double, once for each mean: `cfloat<16,5>` cannot count beyond 65,504.

**Multigrid.** Each coarse cell stands for 2 × 2 × 2 fine ones. Residuals go down as sums, corrections come up as copies, and each grid gets one sweep of damped Jacobi on the way down and one on the way up. All of
its matrices are small whole numbers, and in a box of 8, 16, 32, 64 or 128 cells per side each is *exact* in `posit<8,2>`. Only the vectors round.

Iterations to 1e-8 in double, with the operations of the whole solve in millions, removing the constant included:

| cells per side | unknowns | none | Jacobi | SSOR | IC(0) | multigrid |
|---|---|---|---|---|---|---|
| 8 | 512 | 40 (0.63 M) | 37 (0.60 M) | 21 (0.68 M) | 19 (**0.44 M**) | **15** (0.66 M) |
| 16 | 4,096 | 82 (10.5 M) | 79 (10.4 M) | 42 (11.3 M) | 38 (7.2 M) | **19** (**7.0 M**) |
| 32 | 32,768 | 169 (175 M) | 166 (177 M) | 82 (180 M) | 75 (116 M) | **23** (**69 M**) |
| 64 | 262,144 | 348 (2,900 M) | 345 (2,970 M) | 164 (2,900 M) | 150 (1,870 M) | **28** (**681 M**) |

- **Jacobi does nothing here.** The diagonal is 6 nearly everywhere, and dividing by a constant changes nothing.
- **All but multigrid double their iterations when the cells halve.** Multigrid adds four or five.
- **With a sphere** of radius 0.2 in the way, Jacobi needs about a third more iterations and multigrid at most one more.

## How the solution evolves

Pressure builds above the plume's head (blue) and drops below it (red). The two lobes start as spots at the source at iteration 1 and reach the walls by iteration 35.

## Convergence

![Error and residual against iteration for five number types](../img/applications/pressure_projection_3d_convergence.png)

- **More iterations make it worse.** This matrix is singular, and these runs leave the constant in. Every type reaches its best answer and then loses it: double from an error of
  5e-16 at iteration 125 to 5e-9 later on, `posit<48,2>` from 3e-13 to 8e-8, `float` from 2e-7 to 5e-4.
- **The lower the precision, the earlier the loss starts**: after about 110 iterations in `float`, 140 in double.
- **It is not a floor, so no better type removes it.** Stop at the tolerance, which double meets at iteration 79, or [take the constant out](#too-many-iterations).

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Drift along the null space.** In exact arithmetic CG never adds a constant to the residual. Rounding feeds it in, and nothing in CG takes it out.
- **Compatibility.** What flows in must flow out. If $\sum b_i\neq0$ the system has no solution.
- **Over-solving hurts**, within one solve and, much more, over many time steps.

## A leak breaks CG, removing the constant repairs it

Add a little net inflow to $b$, which a closed box cannot have. In a flow code that comes from an inlet and an outlet that do not quite match, or from rounding in the boundary values. The leak is the mean of $b$ over its root mean square. In double:

| leak | constant kept: iterations | error | constant removed: iterations | error |
|---|---|---|---|---|
| 0 to 1e-9 | 79 | 1.2e-9 | 79 | 1.2e-9 |
| 1e-6 | fails | 1.2e-4 | 79 | 1.2e-9 |
| 1e-3 | fails | 1.7e+7 | 79 | 1.2e-9 |
| 0.1 | fails | 2.6e+7 | 79 | 1.2e-9 |

- **CG does not stop near the best answer.** It looks for a pressure that does not exist, and after 237 iterations the error is ten million times the pressure.
- **With the mean removed the leak costs nothing.** The divergence that stays is the leak itself, spread evenly over all cells. No pressure can do better.
- **More bits do not help.** `posit<48,2>` fails at the same leaks as double. `float` is worse off with the constant kept even without a leak.

## Too many iterations

CG with Jacobi told to go on for five times the iterations it needs:

![Error and constant against iteration, in posit<32,2> and in double, with the constant kept and removed](../img/applications/pressure_projection_3d_constant.png)

- **Kept, the constant waits and then jumps.** In `posit<32,2>` it does so after iteration 130, in double after 170. The error has been rising since 110 and 130.
- **Removed, it stays at the rounding level** and the error at its lowest. The dashed lines end where CG reports that it can go no further.
- **A quire only delays the drift, and then it is worse.** `posit<32,2>` with exact sums still has its best answer at iteration 118, where ordinary sums have lost a digit. But at 237 its
  residual is 3.7e-2, against 6.7e-6 with ordinary sums.
- **A sensible tolerance hides all of this.** When MTL5's CG believes that it has converged it computes the true residual, and if that is too large it starts afresh. That interrupts the drift. It
  is why the quire looks like a cure in the table below.

## What each number type achieves

4,096 unknowns, 27,136 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 1.7e-03 | 1.7e-03 | 9.2e-07 |
| `posit<32,2>` | not reached | 2.8e-02 | 2.7e-05 | 5.5e-08 |
| `bposit<32,6,5>` | not reached | 9.2e-06 | 9.1e-06 | 4.4e-07 |
| `takum<32>` | not reached | 5.7e-04 | 1.9e-06 | 1.1e-07 |
| `takum_log<32>` | not reached | 1.5e-06 | 1.5e-06 | n/a |
| `lns<32,23>` | not reached | 3.5e-06 | 3.5e-06 | n/a |
| `cfloat<40,8>` | 82 | 8.2e-09 | 8.2e-09 | 7.9e-09 |
| `posit<40,2>` | 79 | 8.9e-09 | 8.9e-09 | 8.3e-09 |
| `bposit<40,6,5>` | 80 | 7.8e-09 | 7.8e-09 | 7.1e-09 |
| `takum<40>` | 79 | 9.6e-09 | 9.6e-09 | 8.9e-09 |
| `takum_log<40>` | 79 | 9.8e-09 | 6.8e-09 | n/a |
| `lns<40,31>` | 81 | 8.4e-09 | 8.4e-09 | n/a |
| `cfloat<48,11>` | 79 | 8.7e-09 | 1.5e-09 | 8.1e-09 |
| `posit<48,2>` | 79 | 8.0e-09 | 8.0e-09 | 8.0e-09 |
| `bposit<48,6,5>` | 79 | 8.2e-09 | 8.2e-09 | 8.0e-09 |
| `takum<48>` | 79 | 8.3e-09 | 8.3e-09 | 8.0e-09 |
| `takum_log<48>` | 79 | 8.2e-09 | 1.1e-10 | n/a |
| `lns<48,36>` | 79 | 8.8e-09 | 1.6e-09 | n/a |
| `posit<56,2>` | 79 | 8.0e-09 | 6.2e-09 | 8.0e-09 |
| `bposit<56,6,5>` | 79 | 8.0e-09 | 2.7e-09 | 8.0e-09 |
| `takum<56>` | 79 | 8.0e-09 | 8.0e-09 | 8.0e-09 |
| `double` | 79 | 8.0e-09 | 2.5e-09 | 8.0e-09 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

**These runs kept the constant.** With it removed the iterations to 1e-8 are the same, but the lowest residual is a property of the type again, and not of when the drift began. These are from the application, which makes the longer
run only for types that reached 1e-8. The prototype above makes it for all, and that is why `float` and `posit<32,2>` differ there:

| type | kept | kept, quire | removed | removed, quire |
|---|---|---|---|---|
| `float` | 1.7e-3 | not run | 8.6e-6 | not run |
| `posit<32,2>` | 2.8e-2 | 5.5e-8 | 1.6e-7 | 5.7e-8 |
| `cfloat<40,8>` | 8.2e-9 | 7.9e-9 | 8.1e-9 | 7.9e-9 |
| `posit<40,2>` | 8.9e-9 | 8.3e-9 | 2.4e-9 | 2.4e-9 |
| `posit<48,2>` | 8.0e-9 | 8.0e-9 | 1.0e-11 | 1.0e-11 |
| `takum<48>` | 8.3e-9 | 8.0e-9 | 2.0e-11 | 1.9e-11 |
| `double` | 2.5e-9 | 8.0e-9 | 2.0e-14 | not run |

`posit<32,2>` has 50 times less residual than `float` in the same 32 bits. The quire gains a factor of 3 there, and next to nothing in 40 and 48 bits: rows of seven small whole numbers leave it little to do.

## A hundred time steps in few bits

Smoke rises for 100 steps. Everything is computed in double except the pressure, so the precision of the pressure is the only thing that differs. CG with multigrid, 4,096 unknowns, started from the last pressure. The tolerance is for the divergence that a
step may leave, relative to what the projection found:

| type | 1e-2 | 1e-3 | 1e-6 | 1e-9 |
|---|---|---|---|---|
| `cfloat<16,5>` | 1 step above | diverges | diverges | 100 steps above |
| `posit<16,2>` | **3.2** | 15 steps above | diverges | diverges |
| `posit<20,2>`, `cfloat<24,8>` | **3.2** | **5.4** | diverges | diverges |
| `posit<24,2>` | **3.2** | **5.4** | 36 steps above | diverges |
| `float`, `posit<32,2>` | **3.2** | **5.4** | **12.1** | 100 and 62 steps above |
| `double` | **3.2** | **5.4** | **12.1** | **18.1** |

Bold: iterations per step where every step met the tolerance. "Diverges": some step left more divergence than it found.

**Failure is not gentle.** A solve that is asked for more than its type can give goes on after its best answer and makes it worse. The next step starts from that.

**Now project again.** Solve only to 1e-2, subtract the gradient, compute the divergence that is left *in double*, and solve for that:

| type | 1e-2 | 1e-3 | 1e-6 | 1e-9 |
|---|---|---|---|---|
| `cfloat<16,5>` | **3.2** | **5.6** | **14.0** | **22.1** |
| `posit<16,2>` | **3.2** | **5.5** | **13.7** | **21.6** |
| `posit<20,2>` and longer | **3.2** | **5.4** | **13.2** | **21.0 to 21.2** |

- **Every type meets every tolerance**, in at most 22% more iterations than double in one go. At 1e-9 the smoke after 100 steps is as close to the exact one in `posit<16,2>` as in double: 2e-11.
- **This is iterative refinement**, and a flow code has it nearly for free. The divergence is the residual, and subtracting a gradient is the update.

So the lowest precision that works is set by how the projection is used:

| tolerance | one solve per step, warm | projected again |
|---|---|---|
| 1e-2 (rough smoke) | `posit<16,2>` | 16 bits |
| 1e-3 (visual effects) | `posit<20,2>`, `cfloat<24,8>` | 16 bits |
| 1e-6 (engineering) | `float`, `posit<32,2>` | 16 bits |
| 1e-9 | double | 16 bits |

### Warm starts

Iterations per step in double, started from zero and from the last pressure:

| tolerance | Jacobi, cold | warm | IC(0), cold | warm | multigrid, cold | warm |
|---|---|---|---|---|---|---|
| 1e-2 | 27.0 | 11.3 | 8.9 | 3.6 | 5.8 | 3.2 |
| 1e-3 | 42.1 | 26.3 | 13.6 | 8.7 | 8.0 | 5.4 |
| 1e-6 | 70.2 | 60.4 | 28.2 | 22.8 | 14.2 | 12.1 |
| 1e-9 | 90.3 | 82.2 | 40.0 | 36.3 | 20.2 | 18.1 |

The last pressure saves the iterations for one or two digits. That is much of the work at 1e-2, and little of it at 1e-9.

### On finer grids, ask less of each solve

One projection to 1e-8, all of CG and multigrid in the type and the residuals in double. Iterations of all inner solves together:

| cells per side, unknowns | each solve to | double alone | `cfloat<16,5>` | with quire | `posit<16,2>` | with quire | `posit<20,2>` | `cfloat<24,8>` |
|---|---|---|---|---|---|---|---|---|
| 16: 4,096 | 1e-2 | 19 | fails | 25 | 25 | 24 | 24 | 24 |
| | 1e-1 | 19 | 25 | 25 | 25 | 25 | 25 | 25 |
| 32: 32,768 | 1e-2 | 23 | fails | fails | fails | fails | 28 | 28 |
| | 1e-1 | 23 | fails | 34 | **32** | 32 | 35 | 30 |
| 48: 110,592 | 1e-1 | 27 | fails | 34 | **40** | 35 | 31 | 32 |

- **`posit<16,2>` and `cfloat<16,5>` run out of digits at 32 cells per side**, if each solve must gain two of them. If it must gain only one they still work, at the price of more products in double: 8 instead of 4.
- **The posit does without a quire, the float does not.** Near 1 `posit<16,2>` has one bit of fraction more than `cfloat<16,5>`, and it has a far wider range. Which of the two decides was not tested.
- **It holds over 100 steps too.** At 32 cells per side and a tolerance of 1e-6, `posit<16,2>` takes 19.1 iterations per step to double's 15.3. `cfloat<16,5>` diverges in step 89.
- **With Jacobi instead of multigrid** `posit<16,2>` needs the quire at 32 cells, and takes 334 iterations. A good preconditioner also saves bits: fewer iterations round less.

## How few bits does the preconditioner need?

CG in double, with the preconditioner built *and* applied in a posit, and, dashed, with IC(0) applied in double but stored in the posit:

![Iterations with four preconditioners in posits of 8 to 32 bits](../img/applications/pressure_projection_3d_precond.png)

- **Multigrid takes 12 bits**: 26 iterations in `posit<12,2>`, against 23 in double. IC(0) and SSOR take 12 as well, and lose one iteration at most.
- **In 8 bits it is lost**, with 230 iterations, though its matrices are still exact. The vectors are not.
- **Storing IC(0) takes 8 bits**, here as everywhere: 76 iterations against 75.
- **`cfloat<16,5>`, `posit<16,2>` and `takum<16>` do equally well**, within a few percent.

## Mixed-precision opportunities

- The most aggressive candidate of the ten, and it works: with multigrid all of CG runs in `posit<16,2>`, as long as the divergence is in double.
- At 110,592 unknowns that is 40 iterations in 16 bits for double's 27, so its vectors move 37% of the data. The eight products in double come on top.
- All values are of order one and the matrix entries are small integers, so the matrix can be stored exactly in 4 bits or not at all.

Iterations when only a part of the solve is in low precision, against 79 for double
throughout. "Fails" means not within five times that.

| type | whole solve with Jacobi, refined in double |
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
| `posit<20,2>` | 153 |
| `bposit<20,6,5>` | 176 |
| `takum<20>` | 160 |
| `lns<20,13>` | 155 |
| `posit<24,2>` | 145 |
| `bposit<24,6,5>` | 149 |
| `takum<24>` | 147 |
| `takum_log<24>` | 147 |
| `lns<24,15>` | 151 |
| `posit<32,2>` | 125 |
| `float` | 125 |

Here each inner solve goes to 1e-2 and sums are ordinary. To 1e-1, `posit<16,2>` converges as well, in 198 iterations (167 with a quire).

**Hardware candidate:** A matrix-free 16-bit stencil engine that runs CG and the V-cycles, beside one unit in double for the divergence. With posits it needs no
exact accumulator up to 110,592 unknowns. Smallest hardware, largest number of solves. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 4,096 | 79 | 8.5 M | < 1 s | < 1 s | 2 s |
| 32,768 | 166 | 144.8 M | 9 s | 9 s | 30 s |
| 262,144 | 345 | 2.4 G | 3 min | 2 min | 9 min |

The application measures the speed of a type first and then sets the estimate next to the measured time (`--study cost`). Here each run had a pinned core, kept the constant, and nothing is added for bias:

| unknowns | type | sums | iterations | estimated | measured | measured / estimated |
|---|---|---|---|---|---|---|
| 4,096 | `posit<48,2>` | ordinary | 79 | 0.44 s | 0.50 s | 1.13 |
| 4,096 | `posit<48,2>` | quire | 79 | 0.49 s | 0.53 s | 1.07 |
| 32,768 | `cfloat<48,11>` | ordinary | 167 | 5.7 s | 7.4 s | 1.29 |
| 32,768 | `posit<48,2>` | ordinary | 166 | 7.5 s | 8.2 s | 1.09 |
| 32,768 | `posit<48,2>` | quire | 166 | 8.4 s | 8.8 s | 1.04 |
| 32,768 | `takum<48>` | ordinary | 166 | 2.0 s | 2.8 s | 1.38 |
| 32,768 | `posit<56,2>` | ordinary | 166 | 8.1 s | 9.9 s | 1.22 |

**The quire costs 7% in emulation now**, and not four times the time as in the first table, which was made with an older version of Universal.

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j --target pressure_projection_3d
export MTL5_NUM_THREADS=1
app=build/applications/krylov/pressure_projection_3d/pressure_projection_3d
$app                                                    # the standard box, in double
$app --precond multigrid --precond-type "posit<12,2>"   # multigrid in 12 bits
$app --leak 1e-3 --constant keep                        # fails; now without --constant keep
$app --obstacle 0.2 --grid 32                           # a sphere in the way
$app --study steps --precond multigrid --type "posit<16,2>"   # a hundred time steps
$app --study steps --precond multigrid --type "posit<16,2>" --grid 32 --rtol 1e-6 --inner 0.1
$app --study refine --precond multigrid --inner 0.1 --grid 32
$app --study nullspace --type double                    # also drift, types, accumulators, precond, bits, cost
$app --help
scripts/plot_pressure.py build/ docs/img/applications/  # the graphs of the constant and the preconditioners
```

The tables of 22 types come from the prototype's probes:

```bash
cmake -B build -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe application_convergence
./build/benchmarks/krylov/application_probe pressure_projection_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine pressure_projection_3d
scripts/plot_convergence.py build/ docs/img/applications/ pressure_projection_3d
```

## Questions to explore

- **How fine can 16 bits go?** At 48 cells per side `posit<16,2>` still works. Where does it stop, and does the quire move that point?
- **12 bits for everything.** With refinement to 1e-1 and a quire, is there a grid on which `posit<12,2>` can project?
- **Where the constant comes in.** Remove it from $b$ only, or only every tenth iteration. How much of the 30% can be saved?
- **A bigger sphere** (`--obstacle 0.3`). Which preconditioner notices?

Next: [3D Stokes flow: the lid-driven cavity and a saddle point](stokes-3d.md)
