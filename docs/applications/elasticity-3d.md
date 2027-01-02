# 3D elasticity: a loaded, porous cantilever

![How the solution takes shape](../img/applications/elasticity_3d.png)

**Solvers:** CG with Jacobi, block-Jacobi, SSOR and IC(0). **Status:** a full application, `elasticity_3d`, with studies and tests, tracked in
[#57](https://github.com/stillwater-sc/mp-iterative/issues/57).

## What

A beam is clamped at one end and pulled down at the other. Spherical pores of a material 1000 times softer run through it, as in printed lattices or bone. Trilinear finite elements give three displacements per node and up to 81 entries per row.

## What we learned

- **Use IC(0), and store it in 8 bits.** CG in `posit<48,2>` takes 56 iterations with the factor held in `posit<8,2>`, against 110 with Jacobi. But *apply* it in
  32 bits or more, and not above a Poisson's ratio of 0.45, where it breaks down. [Bits for the preconditioner](#how-few-bits-does-the-preconditioner-need)
- **32 bits are enough inside double refinement.** `posit<32,2>` with IC(0) then takes 98 iterations to 1e-8, where double alone takes 55. This is for the standard beam:
  around `float`, the slender one below did not converge. [Refinement, type by type](#all-of-cg-in-few-bits-inside-double-refinement)
- **Do not expect a better answer from exact sums alone.** A quire lowers the residual up to 11 times, but the error 3 times at most, and for `posit<32,2>` not at all. What
  remains comes from rounding the matrix. [Errors with and without a quire](#exact-sums-help-the-residual-far-more-than-the-answer)
- **Test a number type on a slender beam.** At a length of 20 heights `float` is 18% off and `posit<32,2>` 1.2%. [Errors by length](#slender-beams-eat-digits)
- **Mind the size of the grid in 48 bits.** To 1e-8 `posit<48,2>` needs 1% more iterations than double at 18,252 unknowns, and 23% more at 135,000. [Number types and grids](#what-each-number-type-achieves)
- **The quire costs no extra time in emulation.** With today's Universal, runs with it take as long as runs without. [Measured run times](#what-a-run-costs)

## Why a Krylov method

Three unknowns per node and 81 entries per row make direct factors enormous, and topology optimization solves this system hundreds of times with changing material. CG with a cheap preconditioner is the workhorse.

## How

**The model.** The beam is cut into cubes. In each, the displacement is trilinear between its eight corners, and the stiffness of a cube is a 24 × 24 matrix.
Adding them up gives three equations for each node, which couples to the 27 nodes around it: $27\times3=81$ entries per row. The nodes at the clamp are held,
those at the tip share the load. What the engineer wants is one number, how far the tip goes down. In steel, 20 mm high and under 1 kN, that is 0.0313 mm; without
the pores beam theory says 0.0293.

**The solver** is CG with a preconditioner. Jacobi divides by the diagonal. Block-Jacobi inverts the 3 × 3 block of each node. SSOR sweeps through all unknowns and back. IC(0) is the
Cholesky factor kept only where $A$ already has entries. To 1e-8 in double, at a Poisson's ratio of 0.3, with the operations of the whole solve in millions:

| elements in the height | unknowns | none | Jacobi | 3 × 3 blocks | SSOR | IC(0) |
|---|---|---|---|---|---|---|
| 6 | 2,646 | 285 (105 M) | 109 (41 M) | 105 (41 M) | 85 (91 M) | **55** (39 M) |
| 12 | 18,252 | 758 (2,150 M) | 215 (613 M) | 211 (624 M) | 154 (1,260 M) | **106** (581 M) |
| 24 | 135,000 | 1,818 (40,300 M) | 426 (9,490 M) | 419 (9,680 M) | 289 (18,600 M) | **212** (9,100 M) |

- **Jacobi is hard to beat.** IC(0) halves the iterations, and each costs nearly twice as much. In all it does 3 to 5% less work.
- **The blocks gain next to nothing.** In a regular mesh the three displacements of one node are hardly coupled to each other.
- **SSOR does more work than Jacobi**, though it needs fewer iterations. Each sweep costs a product with $A$.
- **The iterations double when the elements halve**, with every preconditioner. To stop that takes a coarse grid: multigrid.

CGS and TFQMR never converge on this system, though the matrix is SPD: a useful warning that more general does not mean more robust.

## How the solution evolves

The load is applied at the tip and the clamp is at the root. CG has to carry the information along the whole beam before it can bend: at iteration 7 almost nothing has moved, at 22 the tip starts, at 55 the shape is right to 0.2%. The residual meanwhile is still 0.9. For this problem the residual norm is a poor stopping test.

On a beam 20 times as long as it is high all of this takes longer, and `float` gets it wrong. The beam's color is its error, and the lines are where it should end:

<video controls muted playsinline preload="none" width="1280" height="720" style="width: 100%; height: auto" poster="../img/applications/elasticity_3d_iterates.png" src="../img/applications/elasticity_3d_iterates.mp4" aria-label="CG on a slender beam in double and in float, one above the other: the beam bends under its load, beside the residual and the error against iteration. Double reaches the true shape at iteration 400, float passes it at 498 and ends 18 percent too low"></video>

[Every iterate in `double` and in `float`](../img/applications/elasticity_3d_iterates.mp4) (31 seconds, no sound). Iterations 320 to 560 have a frame each, the rest every fourth one.

- **Nothing seems to happen for 380 iterations.** The tip has gone 13% of the way, and the residual is *above* where it began.
- **Then `double` is done within 20.** Between iterations 385 and 400 the tip goes from 33% to 99.8% of its way. Just before, at 387, the residual is at its
  highest, 171. At 402 the error is below 0.1% and the residual still 8.
- **`float` needs 100 iterations more, and does not stop where it should.** At iteration 498 it is within 1% of the truth, by chance. Then it sinks on, to 18% too deep.
- **CG is not to blame for that.** Solve the system exactly after rounding its matrix to `float`, and that beam is 18% off too. `float` has found the right answer for a beam that is softer
  than ours. Better sums would not help, and nor does [refinement](#all-of-cg-in-few-bits-inside-double-refinement): `float` never solves for the first correction to 1e-2. More digits in the
  matrix do. `posit<32,2>` has them in the same 32 bits, and [ends 1.2% off](#slender-beams-eat-digits).

## Convergence

![Error and residual against iteration for five number types](../img/applications/elasticity_3d_convergence.png)

- **The residual first goes the wrong way.** It climbs to 7.5 at iteration 43, while the load travels down the beam. The error, which is
  what CG works on (in the energy norm), falls all along. At iteration 55 the residual is 0.9 and the error 0.2%.
- **After that it is the other way round for low precision**: the floors lie high, 7.6e-4 for `float`, because every one of the 81-term
  row sums is rounded.
- **CG's own residual keeps falling** (dashed). In `float` it says 3e-10 at the end, where the truth is 7.6e-4.

The runs have no tolerance and 2.5 times double's iterations, as in the "lowest residual" columns below.

## Where the numerics get hard

- **Long row sums.** 81 products per row, many of which cancel. In the residual this is a first-order effect; the next section shows what it does to the answer.
- **Bending is a small difference.** Tip deflection scales with $(L/h)^3$: large nodal forces nearly cancel to leave a small load. [A slender beam](#slender-beams-eat-digits) loses all the digits of `float`.
- **Locking.** As Poisson's ratio approaches 0.5 the volumetric stiffness grows without bound, and $\kappa$ with it.
- **Soft pores are harmless.** Without a preconditioner they cost up to 3.5 times the iterations, but the diagonal knows about them: with Jacobi it is 102 iterations for a solid
  beam and 109 for pores a million times softer than the beam. No number type notices the difference.

## Exact sums help the residual far more than the answer

A quire adds up the products of a row without any rounding, and rounds once at the end. With 81 terms per row this should be its best case, and in the residual it is:
the floor falls 11 times for `posit<32,2>`, 9 times for `posit<40,2>` and 7 times for `cfloat<48,11>`. Now look at the displacements.

![Residual floor and error in the displacements for five types, with ordinary and with exact sums](../img/applications/elasticity_3d_sums.png)

| type | error, ordinary sums | error, quire | error when only $A$ and $b$ are rounded |
|---|---|---|---|
| `posit<32,2>` | 7.0e-6 | 7.9e-6 | 7.9e-6 |
| `cfloat<40,8>` | 5.6e-7 | 1.9e-7 | 1.9e-7 |
| `posit<40,2>` | 1.1e-8 | 4.3e-9 | 5.6e-9 |
| `cfloat<48,11>` | 2.4e-8 | 2.0e-8 | 2.0e-8 |
| `posit<48,2>` | 3.2e-10 | 1.5e-10 | 1.4e-10 |

The last column is the error of a *perfect* solver that is handed the matrix in that type. With a quire, CG is that perfect solver: the error
falls 2 to 3 times for `cfloat<40,8>`, `posit<40,2>` and `posit<48,2>`, and then stops. **What is left is not the arithmetic but the matrix**: its entries were rounded
before the first iteration. For `posit<32,2>` and `cfloat<48,11>` ordinary sums are at that limit already, or close to it, and the quire gains next to nothing.

So a quire gains more here if the matrix is held in more bits than the vectors, or if the loop around it computes its residuals with the matrix in double. In
the second case it pays at once: see [refinement](#all-of-cg-in-few-bits-inside-double-refinement).

Where the quire goes matters as well. In $Ax$ alone it does all the good for the 40- and 48-bit types. `posit<32,2>` needs it in the dot products too (`--study accumulators`).

## What each number type achieves

2,646 unknowns, 168,948 matrix entries, `cg`. The residual is
$\|b-Ax\|/\|b\|$ for the system in double, evaluated in extended precision. "Not reached"
means not within three times double's iterations. The lowest residual is the better of that
run and one of 2.5 times double's iterations.

| type | iterations to 1e-8 | residual there | lowest residual, naive | lowest residual, quire |
|---|---|---|---|---|
| `float` | not reached | 8.1e-04 | 7.6e-04 | 2.4e-04 |
| `posit<32,2>` | not reached | 1.4e-04 | 1.4e-04 | 1.3e-05 |
| `bposit<32,6,5>` | not reached | 4.3e-04 | 3.3e-04 | 6.3e-05 |
| `takum<32>` | not reached | 2.4e-04 | 2.4e-04 | 4.3e-05 |
| `takum_log<32>` | not reached | 2.9e-04 | 2.9e-04 | n/a |
| `lns<32,23>` | not reached | 7.9e-04 | 7.6e-04 | n/a |
| `cfloat<40,8>` | not reached | 1.5e-06 | 1.5e-06 | 3.7e-07 |
| `posit<40,2>` | not reached | 3.4e-07 | 3.4e-07 | 4.0e-08 |
| `bposit<40,6,5>` | not reached | 1.1e-06 | 1.1e-06 | 1.7e-07 |
| `takum<40>` | not reached | 5.6e-07 | 5.6e-07 | 8.7e-08 |
| `takum_log<40>` | not reached | 8.4e-07 | 8.4e-07 | n/a |
| `lns<40,31>` | not reached | 2.7e-06 | 2.4e-06 | n/a |
| `cfloat<48,11>` | not reached | 9.6e-08 | 9.6e-08 | 1.5e-08 |
| `posit<48,2>` | 110 | 8.1e-09 | 2.2e-09 | 1.7e-09 |
| `bposit<48,6,5>` | 110 | 8.6e-09 | 6.5e-09 | 5.3e-09 |
| `takum<48>` | 110 | 8.0e-09 | 4.3e-09 | 3.3e-09 |
| `takum_log<48>` | 110 | 7.8e-09 | 3.9e-09 | n/a |
| `lns<48,36>` | not reached | 3.4e-08 | 3.4e-08 | n/a |
| `posit<56,2>` | 109 | 8.9e-09 | 7.7e-12 | 7.2e-12 |
| `bposit<56,6,5>` | 109 | 7.9e-09 | 2.5e-11 | 2.5e-11 |
| `takum<56>` | 109 | 8.9e-09 | 1.8e-11 | 1.3e-11 |
| `double` | 109 | 7.7e-09 | 1.8e-12 | 1.8e-12 |

"n/a": most products of a logarithmic type are irrational, and the binary fixed point of a quire cannot hold those exactly. [Number formats](number-formats.md) compares the families.

**With IC(0)** the floors stay where they are, and `posit<48,2>` and `takum<48>` take 55 iterations like double. **On finer grids** the gap to double opens:

| unknowns | double | `posit<48,2>` | its residual floor | `takum<48>` |
|---|---|---|---|---|
| 2,646 | 109 | 110 | 2.2e-9 | 110 |
| 18,252 | 215 | 217 | 6.7e-9 | 217 |
| 135,000 | 426 | 525 | not measured | not measured |

With 135,000 unknowns the tolerance is close to the floor, and `posit<48,2>` pays 23% more iterations to get there. There IC(0), held in `posit<8,2>` and
applied in `float`, takes 251 iterations. In double it takes 212.

**The tip is as wrong as the rest of the beam.** In double, CG gets the deflection right to 2e-14 where the field has 1e-11, since
its error goes with the square of the energy error. In low precision that bonus is gone. Rounding the matrix makes the beam a little stiffer or softer, and the tip shows all of it: 7e-6 in `posit<32,2>`, 6e-5 in `float`. For most
engineering that is still plenty.

## Is it right?

**The patch test.** Give the surface of a block a displacement that is linear in $x$, $y$ and $z$. The elements can hold it exactly, so the nodes inside must fall in line, at
any Poisson's ratio. They do, to 3e-15 at a ratio of 0.3 and 2e-14 at 0.499 (`--study patch`).

**Beam theory.** The deflection of a solid beam over that of Timoshenko's theory, which adds shear to bending:

| elements in the height | length 3 | length 10 | length 20 |
|---|---|---|---|
| 1 | 0.629 | 0.643 | 0.646 |
| 2 | 0.841 | 0.869 | 0.875 |
| 4 | 0.937 | 0.958 | 0.963 |
| 8 | 0.968 | 0.984 | 0.988 |

Trilinear elements are too stiff in bending, less so as they shrink. The last percent or so is the theory's: it does not know that the clamp also stops the beam from contracting.
**Mind the sizes of the errors.** With six elements in the height the mesh is off by 4%. The 7e-6 of a 32-bit posit is nowhere near it.

## Slender beams eat digits

The same section, made longer. Error in the displacements with Jacobi, to 1e-8 or as far as the type goes:

| length over height | iterations, double | `float` | `posit<32,2>` | `cfloat<40,8>` | `posit<40,2>` | `cfloat<48,11>` | `posit<48,2>` | `takum<48>` |
|---|---|---|---|---|---|---|---|---|
| 1 | 60 | 4.6e-6 | 3.5e-7 | 2.4e-9 | 4.2e-9 | **7.3e-10** | **3.1e-10** | **2.2e-10** |
| 2 | 86 | 1.0e-5 | 1.3e-6 | 3.1e-8 | 3.9e-9 | 4.6e-9 | **1.7e-10** | **4.6e-11** |
| 3 | 109 | 5.9e-5 | 7.0e-6 | 5.6e-7 | 1.1e-8 | 2.4e-8 | **3.2e-10** | **1.6e-10** |
| 5 | 153 | 6.4e-4 | 4.7e-5 | 3.6e-6 | 2.5e-8 | 1.5e-7 | **1.4e-9** | **5.8e-10** |
| 10 | 262 | 9.1e-3 | 8.0e-4 | 2.0e-5 | 6.2e-7 | 2.2e-6 | 1.7e-8 | 8.4e-9 |
| 20 | 621 | 0.18 | 1.2e-2 | 2.8e-4 | 8.7e-6 | 3.2e-5 | 2.1e-7 | 6.5e-8 |

Bold: the true residual got to 1e-8.

- **This is the real test of a number type here.** From a length of 3 to one of 20 every type loses about three digits.
- **`float` fails**: 18% at length 20 is useless, and [it is all the rounded matrix](#how-the-solution-evolves). `posit<32,2>` has 1.2% there, 15 times better in the same 32 bits.
- **48 bits stop reaching 1e-8 at length 10**, and even double's floor climbs to 3e-9 at length 20. With a quire `posit<48,2>` gets to 1e-8 at length 10, not at 20.

## Locking

Rubber hardly changes its volume. Near a Poisson's ratio of 0.5 the matrix punishes every change of volume, and trilinear elements cannot bend without one:

| Poisson's ratio | solid beam over theory | none | Jacobi | 3 × 3 blocks | SSOR | IC(0) | residual floor, `posit<48,2>` | `cfloat<48,11>` |
|---|---|---|---|---|---|---|---|---|
| 0 | 0.99 | 226 | 88 | 88 | 73 | 56 | 1.6e-9 | 2.7e-8 |
| 0.3 | 0.96 | 285 | 109 | 105 | 85 | 55 | 2.2e-9 | 9.6e-8 |
| 0.45 | 0.89 | 460 | 194 | 176 | 156 | 59 | 6.0e-9 | 1.7e-7 |
| 0.49 | 0.76 | 879 | 388 | 350 | 340 | breaks down | 8.9e-9 | 1.5e-6 |
| 0.499 | 0.49 | 1,499 | 1,082 | 970 | 987 | breaks down | 2.2e-7 | 2.3e-5 |
| 0.4999 | 0.24 | 3,164 | 2,819 | 2,558 | 2,777 | breaks down | 3.9e-6 | 1.5e-4 |

- **The mesh fails before the arithmetic does.** At 0.4999 the beam bends a quarter of what it should, in any precision. An exact solution of a bad discretization is no use; rubber needs other elements.
- **IC(0) is best until it breaks.** At 0.46 and above a pivot goes negative, in double. That has nothing to do with rounding: an incomplete factor exists for certain only for
  special matrices, and a stiffness matrix is not one. The program says so and stops.
- **Keep the zeros.** 28% of the 169,000 stored entries are zero but for rounding, 1e-17 or so. They look like waste. But IC(0) fills in only where $A$ has an entry, and
  without those places it takes 65 iterations instead of 55 at 0.3, and breaks down from 0.40.
- **`posit<48,2>` holds out to 0.49.** `takum<48>` just misses there, with 1.4e-8, and `cfloat<48,11>` does not reach 1e-8 even at 0.

## How few bits does the preconditioner need?

CG in double, with the preconditioner built *and* applied in a posit, and, dashed, with IC(0) computed and applied in double but stored in the posit:

![Iterations with four preconditioners in posits of 8 to 32 bits](../img/applications/elasticity_3d_precond.png)

- **Storing IC(0) takes 8 bits**: 56 iterations in `posit<8,2>` and in `cfloat<8,4>`, against 55. The same on the finer grid: 106 in both. The
  [heat sink](heat-sink-2d.md) and the [reservoir](reservoir-3d.md) say so too, and here the matrix needs no scaling for it.
- **Applying takes 32.** Even Jacobi, one multiplication per unknown, goes from 109 to 156 iterations in 24 bits. It is not the rounded diagonal that hurts, it is the
  rounded *vector*. CG counts on each new residual being orthogonal to the last preconditioned one, and that rounding breaks it.
- **16 bits cost the same in every format**: 93 to 97 iterations with IC(0) in `posit<16,2>`, `takum<16>` and `cfloat<16,5>`.

**The combination works.** CG in `posit<48,2>`, with the factor of IC(0) in `posit<8,2>`, in all 2,646 unknowns:

| the factor is applied in | iterations |
|---|---|
| `posit<48,2>` with Jacobi instead, for comparison | 110 |
| double | 56 |
| `posit<32,2>` | 56 |
| `float` | 59 |
| `posit<24,2>` | 73 |

## All of CG in few bits, inside double refinement

Residuals and updates in double, and around them CG wholly in the type, each time to 1e-2. Iterations of all the inner solves together, against 109 in double with Jacobi and 55 with IC(0):

| type | Jacobi | Jacobi, quire | IC(0) | IC(0), quire |
|---|---|---|---|---|
| `posit<16,2>`, `posit<20,2>`, `cfloat<24,8>` | fails | fails | fails | fails |
| `posit<24,2>` | 395 | 292 | 162 | 157 |
| `float` | 273 | n/a | 114 | n/a |
| `posit<32,2>` | 256 | **179** | **98** | 99 |
| `cfloat<40,8>` | 211 | 180 | 121 | 120 |
| `posit<40,2>` | 212 | 209 | 120 | 120 |

- **Here the quire earns its keep**: with Jacobi it saves 30% of the iterations of `posit<32,2>` and 26% of those of `posit<24,2>`. The double residual outside takes care of the rounded matrix.
- **With IC(0) it does not.** Half as many iterations leave half as much error to add up.
- **`posit<24,2>` converges where `cfloat<24,8>` fails.** Near 1 it has four more bits of fraction. That makes the difference, quire or not.

## Mixed-precision opportunities

- `posit<48,2>` finishes in 110 iterations against double's 109. `cfloat<48,11>`, equally wide, stalls at 9.6e-8.
- CG in `posit<48,2>` with IC(0) held in 8 bits takes 56 iterations. The preconditioner then moves an eighth of the data it would in double.
- CG in `posit<32,2>` with IC(0), inside double refinement, takes 98.

**Hardware candidate:** An 81-term exact dot-product unit, for the inner solves of a refinement with a cheap preconditioner. On its own it lowers the residual about ten times, and the error at most three. See [hardware opportunities](hardware.md).

## What a run costs

Predicted for one core of an i7-12700K at Universal's emulation speed, with double's iteration
counts and 25% added for the model's known bias. See [the cost model](cost-model.md).

| unknowns | iterations | operations | `posit<32,2>` | `posit<48,2>` | `posit<48,2>` + quire |
|---|---|---|---|---|---|
| 2,646 | 109 | 40.6 M | 3 s | 3 s | 11 s |
| 18,252 | 215 | 612.6 M | 38 s | 38 s | 3 min |
| 135,000 | 426 | 9.5 G | 10 min | 10 min | 42 min |

The application measures the speed of a type first and then sets the estimate next to the measured time (`--study cost`). Here each run had a pinned core and nothing is added for bias:

| unknowns | type | sums | iterations | estimated | measured | measured / estimated |
|---|---|---|---|---|---|---|
| 2,646 | `posit<48,2>` | ordinary | 110 | 2.1 s | 2.4 s | 1.15 |
| 2,646 | `posit<48,2>` | quire | 109 | 2.2 s | 2.2 s | 0.98 |
| 2,646 | `posit<56,2>` | ordinary | 109 | 2.3 s | 2.9 s | 1.23 |
| 2,646 | `posit<56,2>` | quire | 109 | 2.5 s | 2.4 s | 0.95 |
| 2,646 | `takum<48>` | ordinary | 110 | 0.6 s | 0.8 s | 1.41 |
| 18,252 | `posit<48,2>` | ordinary | 217 | 32 s | 36 s | 1.10 |
| 18,252 | `posit<48,2>` | quire | 216 | 33 s | 31 s | 0.93 |
| 135,000 | `posit<48,2>` | ordinary | 525 | 10.1 min | 11.4 min | 1.13 |

**The quire is free in emulation now.** The first table was made with an older version of Universal, in which exact sums took about four times as long. Here they take as long as
ordinary ones, so its last column is too high.

## Try it

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j --target elasticity_3d
export MTL5_NUM_THREADS=1
app=build/applications/krylov/elasticity_3d/elasticity_3d
$app                                                    # the standard beam, in double
$app --type "posit<48,2>" --precond ic0 --precond-store "posit<8,2>"
$app --length 20 --type float                           # a slender beam: 20% off after 20,000 iterations
$app --poisson 0.499                                    # nearly rubber
$app --study types --type "posit<32,2>"                 # the rows of the table of exact sums
$app --study length --type float                        # also poisson, softness
$app --study precond                                    # also solvers, refine, accumulators, theory, patch, cost
$app --help
scripts/plot_elasticity.py build/ docs/img/applications/   # the graphs of the sums and the preconditioners
scripts/animate_iterates.py build/ docs/img/applications/ elasticity_3d   # the video
```

The tables of 22 types come from the prototype's probes:

```bash
cmake -B build -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target application_probe mixed_precision_probe application_convergence
./build/benchmarks/krylov/application_probe elasticity_3d "posit<48,2>"
./build/benchmarks/krylov/mixed_precision_probe refine elasticity_3d
scripts/plot_convergence.py build/ docs/img/applications/ elasticity_3d
```

## Questions to explore

- **Hold the matrix in more bits than the vectors.** How many does it take before the quire improves the displacements of `posit<32,2>`?
- **Correct CG for the rounding of its preconditioner**, with the flexible formula for $\beta$. Does Jacobi in 24 bits then need 109 iterations again?
- **A Poisson's ratio of 0.46.** Add a little to the diagonal before factoring. How much does IC(0) need to survive, and is it still worth it?
- **Shorter or longer pores** (`--pore`). When do they start to matter to the deflection, and when to the solver?

Next: [3D pressure projection: a rising plume, thousands of solves](pressure-projection-3d.md)
